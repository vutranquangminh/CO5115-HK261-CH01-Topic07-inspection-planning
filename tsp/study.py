"""TSP study of TV3 on fixtures (random points, TSPLIB), 30 seeds by default.

    python -m tsp.study [--seeds 30] [--sizes 50 100 200 500 1000] [--out results/tv3]

1. Random points, n = 10, 12, 15: gap of every heuristic to Held-Karp.
2. TSPLIB eil51, berlin52: gap to the published optimum. The instance is fixed, so the seed
   picks the start vertex (start = seed mod n).
3. Scaling, n = 50 .. 1000: time and 2-opt counters, with and without neighbour lists.

Writes raw CSVs, summary_*.csv (median, Q1, Q3) and scaling.png (log-log). lkh runs only when
LKH_BIN is set. These are fixture runs: they check the solvers, they are not pipeline results.
"""
from __future__ import annotations

import argparse
import csv
import os
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from tsp import solve_tour, tour_length
from tsp.tsplib import load_euc2d

FIX = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "tsplib"
OPT = {"eil51": 426, "berlin52": 7542}
HEUR = ["nn", "2opt", "christofides", "doubletree"] + (["lkh"] if os.environ.get("LKH_BIN") else [])
SCALING = {"nn": ("nn", {}), "2opt_nl10": ("2opt", {"neighbour_k": 10}),
           "2opt_full": ("2opt", {"neighbour_k": None})}


def random_D(n, seed):
    # same distribution as tests/: uniform points in the unit cube, Euclidean distances
    P = np.random.default_rng(seed).random((n, 3))
    return np.linalg.norm(P[:, None] - P[None], axis=-1)


def run(D, method, start=0, **kw):
    c = {}
    t0 = time.perf_counter()
    tour = solve_tour(D, method, start=start, counters=c, **kw)
    return tour_length(D, tour), time.perf_counter() - t0, c


def exp_random(seeds):
    rows = []
    for n in (10, 12, 15):
        for s in seeds:
            D = random_D(n, s)
            opt = run(D, "heldkarp")[0]
            for m in HEUR:
                L, dt, _ = run(D, m)
                rows.append(dict(n=n, seed=s, method=m, length=L, opt=opt, gap=L / opt - 1, time=dt))
    return rows


def exp_tsplib(seeds):
    rows = []
    for name, opt in OPT.items():
        D = load_euc2d(FIX / f"{name}.tsp")
        for s in seeds:
            for m in HEUR:
                L, dt, _ = run(D, m, start=s % len(D))
                rows.append(dict(instance=name, seed=s, method=m, length=L, opt=opt, gap=L / opt - 1, time=dt))
    return rows


def exp_scaling(seeds, sizes):
    rows = []
    for n in sizes:
        for s in seeds:
            D = random_D(n, s)
            for variant, (m, kw) in SCALING.items():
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
        rec = dict(zip(by, key))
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
        print("  " + " ".join(f"{k}={rec[k]}" for k in by).ljust(36) + "  ".join(cells))
    return out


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
        print(f"  {v:10s} {np.polyfit(np.log(n), np.log(med), 1)[0]:.2f}")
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
    if "lkh" not in HEUR:
        print("warning: LKH_BIN is not set, lkh is skipped")

    rows = exp_random(seeds)
    write_csv(rows, a.out / "gap_random.csv")
    summarize(rows, ["n", "method"], ["gap"], a.out / "summary_gap_random.csv")
    rows = exp_tsplib(seeds)
    write_csv(rows, a.out / "gap_tsplib.csv")
    summarize(rows, ["instance", "method"], ["gap"], a.out / "summary_gap_tsplib.csv")
    rows = exp_scaling(seeds, a.sizes)
    write_csv(rows, a.out / "scaling.csv")
    summary = summarize(rows, ["n", "variant"], ["time", "two_opt_moves", "two_opt_evals"],
                        a.out / "summary_scaling.csv")
    plot_scaling(summary, a.out / "scaling.png")


if __name__ == "__main__":
    main()
