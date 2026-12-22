"""TSP study of TV3 on fixtures (random points, TSPLIB), 30 seeds by default.

    python -m tsp.study [--seeds 30] [--sizes 50 100 200 500 1000] [--out results/tv3]

1. Random points, n = 10, 12, 15: gap of every heuristic to Held-Karp. The seed draws the
   instance; the start is always 0.
2. TSPLIB eil51, berlin52: gap to the published optimum. The instance is fixed, so the seed
   picks the start vertex (start = seed mod n) and, for LKH, its SEED (seed + 1); the other
   solvers are deterministic.
3. Scaling, n = 50 .. 1000: time and 2-opt counters of nn, 2-opt (with and without neighbour
   lists), double-tree and Christofides. Christofides runs only CHRISTOFIDES_BIG_SEEDS seeds
   for n > 500, because its O(n^3) matching takes about a minute per run at n = 1000.
4. Statistics on the random gaps: paired Wilcoxon tests with Holm correction, how often 2-opt
   hits OPT, and the largest gap of each method.

Writes raw CSVs, summary_*.csv (median, Q1, Q3, runs), stats_*.csv and scaling.png (log-log).
lkh runs only when LKH_BIN is set. These are fixture runs: they check the solvers, they are
not pipeline results.
"""
from __future__ import annotations

import argparse
import csv
import os
import platform
import sys
import time
from collections import defaultdict
from importlib.metadata import version
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

from tsp import solve_tour, tour_length
from tsp.tsplib import load_euc2d

FIX = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "tsplib"
OPT = {"eil51": 426, "berlin52": 7542}
HEUR = ["nn", "2opt", "christofides", "doubletree"] + (["lkh"] if os.environ.get("LKH_BIN") else [])
SCALING = {"nn": ("nn", {}), "2opt_nl10": ("2opt", {"neighbour_k": 10}),
           "2opt_full": ("2opt", {"neighbour_k": None}), "doubletree": ("doubletree", {}),
           "christofides": ("christofides", {})}
CHRISTOFIDES_BIG_SEEDS = 5          # seeds of Christofides for n > 500
PAIRS = [("2opt", "christofides"), ("christofides", "nn"), ("nn", "doubletree")]
OPT_TOL = 1e-9                      # gap below this counts as hitting OPT


def cpu_name() -> str:
    if sys.platform == "win32":   # platform.processor() only gives the family on Windows
        import winreg
        key = winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0")
        return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    if sys.platform == "darwin":  # platform.processor() only gives "arm" or "i386" on macOS
        import subprocess
        try:
            return subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True,
                                  text=True).stdout.strip() or platform.machine()
        except OSError:
            return platform.machine() or "unknown"
    try:
        with open("/proc/cpuinfo") as f:
            return next(l.split(":", 1)[1].strip() for l in f if l.startswith("model name"))
    except (OSError, StopIteration):
        return platform.processor() or "unknown"


def ram_gb() -> float:
    if sys.platform == "win32":
        import ctypes

        class MemStatus(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong)] + [
                (n, ctypes.c_ulonglong) for n in ("total", "avail", "tpf", "apf", "tv", "av", "aev")]

        m = MemStatus(dwLength=ctypes.sizeof(MemStatus))
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.total / 2**30
    return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30


def environment() -> str:
    """One line naming the machine, Python, the packages and the LKH binary of a run."""
    pkgs = " ".join(f"{p} {version(p)}" for p in ("numpy", "scipy", "networkx"))
    return (f"environment: {platform.platform()} | {cpu_name()}, {os.cpu_count()} logical cores | "
            f"RAM {ram_gb():.1f} GiB | Python {sys.version.split()[0]} | {pkgs} | "
            f"LKH_BIN={os.environ.get('LKH_BIN', '(not set)')}")


def random_D(n, seed):
    # same distribution as tests/: uniform points in the unit cube, Euclidean distances
    P = np.random.default_rng(seed).random((n, 3))
    return np.linalg.norm(P[:, None] - P[None], axis=-1)


def run(D, method, start=0, **kw):
    c = {}
    t0 = time.perf_counter()
    tour = solve_tour(D, method, start=start, counters=c, **kw)
    return tour_length(D, tour), time.perf_counter() - t0, c


def lkh_seed(method, seed):
    """LKH is randomised: each experiment seed gets its own LKH SEED (LKH wants a positive one)."""
    return {"seed": seed + 1} if method == "lkh" else {}


def exp_random(seeds):
    rows = []
    for n in (10, 12, 15):
        for s in seeds:
            D = random_D(n, s)
            opt = run(D, "heldkarp")[0]
            for m in HEUR:
                L, dt, _ = run(D, m, **lkh_seed(m, s))
                rows.append(dict(n=n, seed=s, method=m, length=L, opt=opt, gap=L / opt - 1, time=dt))
    return rows


def exp_tsplib(seeds):
    rows = []
    for name, opt in OPT.items():
        D = load_euc2d(FIX / f"{name}.tsp")
        for s in seeds:
            start = s % len(D)
            for m in HEUR:
                L, dt, _ = run(D, m, start=start, **lkh_seed(m, s))
                rows.append(dict(instance=name, seed=s, start=start, method=m, length=L, opt=opt,
                                 gap=L / opt - 1, time=dt))
    return rows


def exp_scaling(seeds, sizes):
    rows = []
    for n in sizes:
        for s in seeds:
            D = random_D(n, s)
            for variant, (m, kw) in SCALING.items():
                if variant == "christofides" and n > 500 and s >= CHRISTOFIDES_BIG_SEEDS:
                    continue
                L, dt, c = run(D, m, **kw)
                rows.append(dict(n=n, seed=s, variant=variant, length=L, time=dt,
                                 two_opt_moves=c.get("two_opt_moves", ""),
                                 two_opt_evals=c.get("two_opt_evals", ""),
                                 two_opt_rounds=c.get("two_opt_rounds", "")))
        print(f"  scaling n={n} done", flush=True)
    return rows


def write_csv(rows, path):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def summarize(rows, by, cols, path):
    """Median, Q1 and Q3 of `cols` per group; printed and written to `path`."""
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in by)].append(r)
    out = []
    for key in sorted(groups):
        rec = dict(zip(by, key), runs=len(groups[key]))
        for c in cols:
            v = [r[c] for r in groups[key] if r[c] != ""]
            q1, med, q3 = np.percentile(v, [25, 50, 75]) if v else ("", "", "")
            rec.update({f"{c}_median": med, f"{c}_q1": q1, f"{c}_q3": q3})
        out.append(rec)
    write_csv(out, path)
    print(f"\n== {path.stem}: median [Q1, Q3] ==")
    for rec in out:
        cells = [f"{c}={rec[c + '_median']:.4g} [{rec[c + '_q1']:.4g}, {rec[c + '_q3']:.4g}]"
                 for c in cols if rec[c + "_median"] != ""]
        print("  " + " ".join(f"{k}={rec[k]}" for k in by).ljust(36)
              + f" runs={rec['runs']:<3d} " + "  ".join(cells))
    return out


def holm(p):
    """Holm step-down adjusted p-values, in the input order."""
    order = np.argsort(p)
    adj, run_max = np.empty(len(p)), 0.0
    for i, j in enumerate(order):
        run_max = max(run_max, min(1.0, (len(p) - i) * p[j]))
        adj[j] = run_max
    return adj


def gap_stats(rand_rows, tsplib_rows, out):
    """Paired Wilcoxon + Holm on the random gaps, 2-opt OPT hits, largest gap per method."""
    gap = {(r["n"], r["method"], r["seed"]): r["gap"] for r in rand_rows}
    ns = sorted({r["n"] for r in rand_rows})
    seeds = sorted({r["seed"] for r in rand_rows})
    tests = []
    for a, b in PAIRS:
        for n in ns:
            x = np.array([gap[n, a, s] for s in seeds])
            y = np.array([gap[n, b, s] for s in seeds])
            tests.append(dict(n=n, a=a, b=b, seeds=len(seeds), median_gap_a=np.median(x),
                              median_gap_b=np.median(y), a_wins=int((x < y).sum()),
                              ties=int((x == y).sum()), p_raw=wilcoxon(x, y).pvalue))
    for t, p in zip(tests, holm([t["p_raw"] for t in tests])):
        t["p_holm"] = p
        t["significant_0.05"] = p < 0.05
    write_csv(tests, out / "stats_wilcoxon.csv")
    print(f"\n== stats_wilcoxon: paired two-sided Wilcoxon on random gaps, Holm over {len(tests)} tests ==")
    for t in tests:
        print(f"  n={t['n']:<3d} {t['a']:>12s} vs {t['b']:<12s} median {100 * t['median_gap_a']:5.1f}% vs "
              f"{100 * t['median_gap_b']:5.1f}%  a better on {t['a_wins']}/{t['seeds']} (ties {t['ties']})  "
              f"p_raw={t['p_raw']:.2g}  p_holm={t['p_holm']:.2g}  {'*' if t['significant_0.05'] else 'ns'}")

    hits = defaultdict(lambda: [0, 0])
    for r in rand_rows:
        hits["random", f"n={r['n']}", r["method"]][0] += r["gap"] < OPT_TOL
        hits["random", f"n={r['n']}", r["method"]][1] += 1
    for r in tsplib_rows:
        hits["tsplib", r["instance"], r["method"]][0] += r["gap"] < OPT_TOL
        hits["tsplib", r["instance"], r["method"]][1] += 1
    hits = [dict(data=d, instance=i, method=m, hits=h, runs=k) for (d, i, m), (h, k) in sorted(hits.items())]
    write_csv(hits, out / "stats_opt_hits.csv")
    print(f"\n== stats_opt_hits: runs with gap < {OPT_TOL:g} (Held-Karp OPT or published TSPLIB OPT) ==")
    for h in hits:
        print(f"  {h['data']:7s} {h['instance']:9s} {h['method']:12s} {h['hits']}/{h['runs']}")

    worst = []
    for data, rows in (("random", rand_rows), ("tsplib", tsplib_rows)):
        for m in sorted({r["method"] for r in rows}):
            g = [r for r in rows if r["method"] == m]
            w = max(g, key=lambda r: r["gap"])
            where = f"n={w['n']}" if data == "random" else f"{w['instance']} start={w['start']}"
            worst.append(dict(data=data, method=m, runs=len(g), max_gap=w["gap"],
                              at=f"{where} seed={w['seed']}"))
    write_csv(worst, out / "stats_max_gap.csv")
    print("\n== stats_max_gap: largest gap per method over all runs ==")
    for w in worst:
        print(f"  {w['data']:7s} {w['method']:12s} {100 * w['max_gap']:5.1f}%  ({w['runs']} runs, at {w['at']})")


def plot_scaling(summary, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 4.5))
    print("\n== log-log slope of time against n (empirical exponent) ==")
    for v in SCALING:
        s = [r for r in summary if r["variant"] == v]
        n = np.array([r["n"] for r in s], float)
        med = np.array([r["time_median"] for r in s])
        err = [med - [r["time_q1"] for r in s], [r["time_q3"] for r in s] - med]
        ax.errorbar(n, med, yerr=err, marker="o", capsize=3, label=v)
        runs = ", ".join(f"{int(r['n'])}:{r['runs']}" for r in s)
        print(f"  {v:12s} {np.polyfit(np.log(n), np.log(med), 1)[0]:.2f}   (runs per n: {runs})")
    ax.set(xscale="log", yscale="log", xlabel="n", ylabel="time (s), median and IQR",
           title="TSP solvers: running time against n")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--sizes", type=int, nargs="+", default=[50, 100, 200, 500, 1000])
    ap.add_argument("--out", type=Path, default=Path("results/tv3"))
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    seeds = range(a.seeds)
    print(environment(), flush=True)
    if "lkh" not in HEUR:
        print("warning: LKH_BIN is not set, lkh is skipped")
    print(f"seeds 0..{a.seeds - 1}. Random: the seed draws the instance, start = 0. TSPLIB: the instance "
          "is fixed, so the seed sets start = seed mod n; LKH also gets SEED = seed + 1.")

    rand_rows = exp_random(seeds)
    write_csv(rand_rows, a.out / "gap_random.csv")
    summarize(rand_rows, ["n", "method"], ["gap"], a.out / "summary_gap_random.csv")
    tsplib_rows = exp_tsplib(seeds)
    write_csv(tsplib_rows, a.out / "gap_tsplib.csv")
    summarize(tsplib_rows, ["instance", "method"], ["gap"], a.out / "summary_gap_tsplib.csv")
    gap_stats(rand_rows, tsplib_rows, a.out)
    rows = exp_scaling(seeds, a.sizes)
    write_csv(rows, a.out / "scaling.csv")
    summary = summarize(rows, ["n", "variant"], ["time", "two_opt_moves", "two_opt_evals"],
                        a.out / "summary_scaling.csv")
    plot_scaling(summary, a.out / "scaling.png")


if __name__ == "__main__":
    main()
