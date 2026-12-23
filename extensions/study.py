"""TV5 evaluation study: ablation, optimality gap, main comparison, ACO robustness, scaling, profile.

Usage: python -m extensions.study --config configs/tv5_study.json [--quick]

Question per experiment (see summary.md for the answers):
- E1 which lam / beta / local_search to use (tuning seeds only, never the report seeds)
- E2 how far from the exact joint optimum are the two-phase baseline and the joint methods (small instances)
- E3 do the joint methods beat the two-phase baseline on the report instances
- E4 how stable is ACO over seeds, and does it beat the deterministic methods per instance
- E5 how do time, memory and counters scale with |V|; how does the exact DP scale with n

All instances are the synthetic convex box of synthetic.py: results show that the methods work. The report numbers
come from extensions/real_study.py, which runs on the real modules and the benchmark meshes. Every method gets the same budget per experiment (ACO: n_ants x n_iter evaluations).
"""
from __future__ import annotations

import argparse
import cProfile
import csv
import io
import json
import os
import platform
import pstats
import shutil
import subprocess
import time
import tracemalloc
import warnings
from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy import stats  # noqa: E402

from extensions import (aco_joint, box_scene, coverage, distance_aware_greedy, exact_small,  # noqa: E402
                        tour_length)

LABEL = "synthetic convex box"
METHODS = ["greedy2p", "dagreedy", "aco", "aco_nophero"]
PAIRS = [("dagreedy", "greedy2p"), ("aco", "greedy2p"), ("aco_nophero", "greedy2p"), ("aco", "dagreedy"),
         ("aco_nophero", "dagreedy"), ("aco", "aco_nophero")]


# ---------------------------------------------------------------- statistics
# ponytail: duplicates experiments/stats.py (summarize, holm, wilcoxon); real_study.py uses the shared ones.
def summarize(x) -> dict:
    """median, q1, q3, iqr, mean, 95% t-CI half width, min, max, n of a sample."""
    x = np.asarray(x, float)
    q1, med, q3 = np.percentile(x, [25, 50, 75])
    n = len(x)
    ci = float(stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
    return {"n": n, "median": float(med), "q1": float(q1), "q3": float(q3), "iqr": float(q3 - q1),
            "mean": float(x.mean()), "ci95": ci, "min": float(x.min()), "max": float(x.max())}


def holm(ps) -> list[float]:
    """Holm-Bonferroni adjusted p-values, same order as the input."""
    ps = np.asarray(ps, float)
    m = len(ps)
    order = np.argsort(ps)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * ps[i])
        adj[i] = min(1.0, run)
    return adj.tolist()


def wilcoxon(a, b=None) -> tuple[float, float]:
    """Two-sided Wilcoxon signed-rank on a - b (b=None: against zero). Returns (statistic, p); p=1.0 if all zero."""
    d = np.asarray(a, float) - (0.0 if b is None else np.asarray(b, float))
    d = np.atleast_1d(d)
    if np.all(d == 0):
        return 0.0, 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = stats.wilcoxon(d, alternative="two-sided")
    return float(r.statistic), float(r.pvalue)


def test_family(rows: list, experiment: str, pairs) -> None:
    """pairs: list of (a_name, b_name, a_values, b_values or None). Appends Holm-corrected rows to `rows`."""
    res = []
    for an, bn, a, b in pairs:
        st, p = wilcoxon(a, b)
        d = np.asarray(a, float) - (0.0 if b is None else np.asarray(b, float))
        res.append({"experiment": experiment, "a": an, "b": bn, "n": len(d), "median_diff": float(np.median(d)),
                    "statistic": st, "p": p})
    for r, ph in zip(res, holm([r["p"] for r in res])):
        r["p_holm"] = ph
        r["significant"] = bool(ph < 0.05)
    rows.extend(res)


# ---------------------------------------------------------------- helpers
def timed(fn, *args, **kw):
    """Run fn with a fresh counters dict; return (plan, seconds, counters)."""
    c: dict = {}
    t0 = time.perf_counter()
    plan = fn(*args, counters=c, **kw)
    return plan, time.perf_counter() - t0, c


def scene(cfg, seed, n_cands=None, **over):
    kw = dict(cfg["scene"])
    kw.update(over)
    return box_scene(n_cands or cfg["n_cands"], seed=seed, **kw)


def run_method(name, s, tau, lam, aco_kw, seed):
    if name == "greedy2p":
        plan, t, c = timed(distance_aware_greedy, s.Vis, s.areas, tau, s.D, lam=0.0, polish=True)
    elif name == "dagreedy":
        plan, t, c = timed(distance_aware_greedy, s.Vis, s.areas, tau, s.D, lam=lam, polish=True)
    else:  # aco_nophero: alpha = 0 ignores the pheromone, same budget and seed rule (randomised multi-start)
        kw = dict(aco_kw, alpha=0.0) if name == "aco_nophero" else aco_kw
        plan, t, c = timed(aco_joint, s.Vis, s.areas, tau, s.D, seed=seed, **kw)
    return {"plan": plan, "length": tour_length(s.D, plan), "viewpoints": len(plan),
            "coverage": coverage(s.Vis, s.areas, plan), "time": t, "counters": c}


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, restval="")
        w.writeheader()
        w.writerows(rows)


def md_table(header, rows) -> str:
    esc = lambda c: str(c).replace("|", "\\|")  # noqa: E731
    header, rows = [esc(h) for h in header], [[esc(c) for c in r] for r in rows]
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def f(x, nd=3):
    return f"{x:.{nd}f}"


def med_iqr(s, nd=3):
    return f"{f(s['median'], nd)} [{f(s['q1'], nd)}, {f(s['q3'], nd)}]"


def save_fig(fig, name, out, figures):
    fig.tight_layout()
    fig.savefig(out / name, dpi=150)
    plt.close(fig)
    if figures is not None:
        figures.mkdir(parents=True, exist_ok=True)
        shutil.copy(out / name, figures / name)


# ---------------------------------------------------------------- experiments
def e1_ablation(cfg, out, figures):
    seeds, tau, ab = cfg["tuning_seeds"], cfg["tau"], cfg["ablation"]
    scenes = {sd: scene(cfg, sd) for sd in seeds}
    rows = []

    def add(kind, lam, beta, ls, sd, r):
        rows.append({"method": kind, "lam": lam, "beta": beta, "local_search": ls, "seed": sd,
                     "length": r["length"], "viewpoints": r["viewpoints"], "time": r["time"]})

    lam_stats = {}
    for lam in ab["lam"]:
        rs = [run_method("dagreedy", scenes[sd], tau, lam, {}, sd) for sd in seeds]
        for sd, r in zip(seeds, rs):
            add("dagreedy", lam, "", "", sd, r)
        lam_stats[lam] = (summarize([r["length"] for r in rs]), summarize([r["viewpoints"] for r in rs]))
    lam_star = min(ab["lam"], key=lambda L: lam_stats[L][0]["median"])
    print(f"E1 lam done: lam*={lam_star}", flush=True)

    base = dict(cfg["aco"])
    aco_stats = {}

    def aco_cfg(beta, ls):
        kw = dict(base, beta=beta, local_search=ls)
        rs = [run_method("aco", scenes[sd], tau, lam_star, kw, sd) for sd in seeds]
        for sd, r in zip(seeds, rs):
            add("aco", "", beta, ls, sd, r)
        aco_stats[(beta, ls)] = summarize([r["length"] for r in rs])

    for beta in ab["beta"]:
        aco_cfg(beta, True)
    beta_star = min(ab["beta"], key=lambda b: aco_stats[(b, True)]["median"])
    if False in ab["local_search"]:
        aco_cfg(beta_star, False)
    ls_star = min([ls for ls in ab["local_search"] if (beta_star, ls) in aco_stats],
                  key=lambda ls: (aco_stats[(beta_star, ls)]["median"], not ls))
    alpha_stats = {}
    for alpha in ab.get("alpha", []):
        kw = dict(base, beta=beta_star, local_search=ls_star, alpha=alpha)
        rs = [run_method("aco", scenes[sd], tau, lam_star, kw, sd) for sd in seeds]
        for sd, r in zip(seeds, rs):
            rows.append({"method": "aco_alpha", "lam": "", "beta": beta_star, "local_search": ls_star, "alpha": alpha,
                         "seed": sd, "length": r["length"], "viewpoints": r["viewpoints"], "time": r["time"]})
        alpha_stats[alpha] = summarize([r["length"] for r in rs])
    # alpha stays at the configured value (1.0): ACO is defined with pheromone; alpha = 0 is the aco_nophero baseline
    chosen = {"lam": lam_star, "aco": dict(base, beta=beta_star, local_search=ls_star)}
    (out / "chosen.json").write_text(json.dumps(chosen, indent=2))
    write_csv(out / "ablation.csv", rows)
    print(f"E1 done: beta*={beta_star} local_search*={ls_star}", flush=True)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    x = np.arange(len(ab["lam"]))
    for a, k, ylab in ((ax[0], 0, "tour length (m), median and IQR"), (ax[1], 1, "viewpoints (count), median and IQR")):
        med = np.array([lam_stats[L][k]["median"] for L in ab["lam"]])
        q1 = np.array([lam_stats[L][k]["q1"] for L in ab["lam"]])
        q3 = np.array([lam_stats[L][k]["q3"] for L in ab["lam"]])
        a.errorbar(x, med, yerr=[med - q1, q3 - med], marker="o", capsize=4)
        a.set_xticks(x, [str(L) for L in ab["lam"]])
        a.set_xlabel("detour weight lambda (0 = two-phase greedy)")
        a.set_ylabel(ylab)
        a.grid(alpha=0.3)
    fig.suptitle(f"Ablation of lambda, {len(seeds)} tuning instances ({LABEL})", fontsize=10)
    save_fig(fig, "ablation_lambda.png", out, figures)
    return chosen, {"lam_stats": lam_stats, "aco_stats": aco_stats, "alpha_stats": alpha_stats, "beta_star": beta_star, "ls_star": ls_star,
                    "lam_star": lam_star}


def e2_gap(cfg, chosen, out, figures):
    g, tau_f = cfg["gap"], cfg["gap"]["tau_factor"]
    lam, aco_kw = chosen["lam"], chosen["aco"]
    rows, skipped = [], 0
    for sd in range(g["seeds"]):
        s = scene(cfg, sd, g["n_cands"], size=tuple(g["size"]), ensure_coverable=False)
        tau = tau_f * s.coverable
        ex = exact_small(s.Vis, s.areas, tau, s.D)
        lj, lt = ex["joint"]["length"], ex["two_phase"]["length"]
        if lj <= 1e-12:
            skipped += 1
            continue
        row = {"seed": sd, "V": s.Vis.shape[1], "coverable": s.coverable, "L_joint": lj, "k_joint": len(ex["joint"]["order"]),
               "L_two_phase_exact": lt, "k_two_phase_exact": ex["two_phase"]["k"]}
        for m in METHODS:
            r = run_method(m, s, tau, lam, aco_kw, sd)
            row[f"L_{m}"], row[f"k_{m}"] = r["length"], r["viewpoints"]
        rows.append(row)
    write_csv(out / "gap.csv", rows)
    gaps = {"exact two-phase": [100 * (r["L_two_phase_exact"] - r["L_joint"]) / r["L_joint"] for r in rows]}
    for m in METHODS:
        gaps[m] = [100 * (r[f"L_{m}"] - r["L_joint"]) / r["L_joint"] for r in rows]
    tests = []
    test_family(tests, "E2 gap", [(a, b, gaps[a], gaps[b]) for a, b in PAIRS])
    print(f"E2 done: {len(rows)} instances ({skipped} skipped, L_joint = 0)", flush=True)

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.boxplot(list(gaps.values()), tick_labels=list(gaps.keys()))
    ax.set_ylabel("gap to exact joint optimum (%)")
    ax.set_xlabel("method")
    ax.set_title(f"Optimality gap, {len(rows)} small instances ({LABEL})", fontsize=9)
    ax.grid(alpha=0.3, axis="y")
    save_fig(fig, "gap_box.png", out, figures)
    return {"rows": rows, "gaps": gaps, "skipped": skipped, "tests": tests}


def e3_compare(cfg, chosen, out, figures):
    tau, lam, aco_kw = cfg["tau"], chosen["lam"], chosen["aco"]
    rows, vs = [], []
    for sd in range(cfg["report_seeds"]):
        s = scene(cfg, sd)
        vs.append(s.Vis.shape[1])
        for m in METHODS:
            r = run_method(m, s, tau, lam, aco_kw, sd)
            rows.append({"seed": sd, "V": s.Vis.shape[1], "method": m, "length": r["length"],
                         "viewpoints": r["viewpoints"], "coverage": r["coverage"], "time": r["time"],
                         **{k: v for k, v in r["counters"].items()}})
    keys = sorted({k for r in rows for k in r})
    keys = ["seed", "V", "method", "length", "viewpoints", "coverage", "time"] + [k for k in keys if k not in
            ("seed", "V", "method", "length", "viewpoints", "coverage", "time")]
    write_csv(out / "compare.csv", [{k: r.get(k, "") for k in keys} for r in rows])
    col = {m: {q: np.array([r[q] for r in rows if r["method"] == m]) for q in ("length", "viewpoints", "time")}
           for m in METHODS}
    tests = []
    pairs = PAIRS
    for q in ("length", "viewpoints"):
        test_family(tests, f"E3 {q}", [(a, b, col[a][q], col[b][q]) for a, b in pairs])
    print(f"E3 done: {cfg['report_seeds']} instances", flush=True)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.boxplot([col[m]["length"] for m in METHODS], tick_labels=METHODS)
    ax.set_ylabel("tour length (m)")
    ax.set_xlabel("method")
    ax.set_title(f"Tour length, {cfg['report_seeds']} instances ({LABEL})", fontsize=9)
    ax.grid(alpha=0.3, axis="y")
    save_fig(fig, "compare_box.png", out, figures)
    return {"col": col, "tests": tests, "V": summarize(vs)}


def e4_robustness(cfg, chosen, out):
    rb, tau, lam, aco_kw = cfg["robustness"], cfg["tau"], chosen["lam"], chosen["aco"]
    rows, summ, pairs = [], {}, []
    for inst in rb["instances"]:
        s = scene(cfg, inst)
        det = {m: run_method(m, s, tau, lam, aco_kw, inst)["length"] for m in ("greedy2p", "dagreedy")}
        L = []
        for sd in range(rb["seeds"]):
            r = run_method("aco", s, tau, lam, aco_kw, sd)
            L.append(r["length"])
            rows.append({"instance": inst, "seed": sd, "length": r["length"], "viewpoints": r["viewpoints"],
                         "time": r["time"], "dagreedy": det["dagreedy"], "greedy2p": det["greedy2p"]})
        summ[inst] = (summarize(L), det)
        arr = np.array(L)
        pairs.append((f"aco(inst {inst})", "dagreedy", arr - det["dagreedy"], None))
        pairs.append((f"aco(inst {inst})", "greedy2p", arr - det["greedy2p"], None))
    tests = []
    test_family(tests, "E4 robustness", pairs)
    write_csv(out / "robustness.csv", rows)
    print(f"E4 done: {len(rb['instances'])} instances x {rb['seeds']} seeds", flush=True)
    return {"summ": summ, "tests": tests}


def median_time(fn, repeats=3):
    """Median of `repeats` timed runs; returns (result of last run, median seconds, counters of last run)."""
    ts = []
    for _ in range(repeats):
        plan, t, c = fn()
        ts.append(t)
    return plan, float(np.median(ts)), c


def peak_mb(fn):
    tracemalloc.start()
    try:
        fn()
        return tracemalloc.get_traced_memory()[1] / 1e6
    finally:
        tracemalloc.stop()


def e5_scaling(cfg, chosen, out, figures):
    sc, tau, lam = cfg["scaling"], cfg["tau"], chosen["lam"]
    ants, iters = sc["aco_ants"], sc["aco_iter"]
    aco_kw = dict(chosen["aco"], n_ants=ants, n_iter=iters)
    rows = []
    for n in sc["n_cands"]:
        s = scene(cfg, sc["seed"], n)
        dag = lambda: timed(distance_aware_greedy, s.Vis, s.areas, tau, s.D, lam=lam, polish=True)  # noqa: E731
        aco = lambda: timed(aco_joint, s.Vis, s.areas, tau, s.D, seed=sc["seed"], **aco_kw)  # noqa: E731
        plan, t_dag, c_dag = median_time(dag)
        aplan, t_aco, c_aco = median_time(aco)
        mem_dag, mem_aco = peak_mb(dag), peak_mb(aco)  # separate traced runs, never used for timings
        rows.append({"n_cands": n, "V": s.Vis.shape[1], "F": s.Vis.shape[0], "nnz": int(s.Vis.nnz), "S": len(plan),
                     "t_dagreedy": t_dag, "t_aco": t_aco, "ants": c_aco["ants"],
                     "t_aco_per_ant": t_aco / c_aco["ants"], "insertion_evals": c_dag["insertion_evals"],
                     "gain_updates": c_dag["gain_updates"], "steps": c_aco["steps"], "mem_dagreedy_mb": mem_dag,
                     "mem_aco_mb": mem_aco, "steps_per_ant": c_aco["steps"] / c_aco["ants"]})
        print(f"E5 |V|={rows[-1]['V']}: dagreedy {t_dag:.3f}s, aco/ant {rows[-1]['t_aco_per_ant']:.4f}s", flush=True)
    write_csv(out / "scaling.csv", rows)
    lv = np.log([r["V"] for r in rows])
    slopes = {k: float(np.polyfit(lv, np.log([r[k] for r in rows]), 1)[0])
              for k in ("t_dagreedy", "t_aco_per_ant", "nnz", "S", "mem_dagreedy_mb", "mem_aco_mb", "insertion_evals",
                        "gain_updates", "steps_per_ant")}

    ex_rows = []
    gsz = tuple(cfg["gap"]["size"])
    for n in sc["exact_n"]:
        s = scene(cfg, sc["seed"], n, size=gsz, ensure_coverable=False)
        tau_n = cfg["gap"]["tau_factor"] * s.coverable
        _, t, c = median_time(lambda: timed(exact_small, s.Vis, s.areas, tau_n, s.D))
        ex_rows.append({"n": n, "time": t, "dp_states": c["dp_states"], "transitions": c["transitions"]})
    for prev, cur in zip([None] + ex_rows[:-1], ex_rows):
        cur["ratio"] = cur["time"] / prev["time"] if prev else ""
        cur["theory_ratio"] = 2 ** (cur["n"] - prev["n"]) * (cur["n"] / prev["n"]) ** 2 if prev else ""
        cur["transitions_ratio"] = cur["transitions"] / prev["transitions"] if prev else ""
    write_csv(out / "exact_scaling.csv", ex_rows)
    print("E5 exact DP done", flush=True)

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    V = [r["V"] for r in rows]
    ax = axs[0]
    ax.loglog(V, [r["t_dagreedy"] for r in rows], "o-", label=f"dagreedy (slope {slopes['t_dagreedy']:.2f})")
    ax.loglog(V, [r["t_aco_per_ant"] for r in rows], "s-", label=f"ACO per ant (slope {slopes['t_aco_per_ant']:.2f})")
    ax.set_ylabel("time (s)")
    ax.set_title("Wall-clock time", fontsize=10)
    ax = axs[1]
    for k, lab, mk in (("insertion_evals", "dagreedy insertion_evals", "o-"), ("gain_updates", "dagreedy gain_updates", "^-"),
                       ("steps_per_ant", "ACO steps per ant", "s-")):
        ax.loglog(V, [r[k] for r in rows], mk, label=f"{lab} (slope {slopes[k]:.2f})")
    ax.set_ylabel("operation count")
    ax.set_title("Counters (language independent)", fontsize=10)
    for ax in axs:
        ax.set_xlabel("number of candidate viewpoints |V|")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
    fig.suptitle(f"Scaling ({LABEL})", fontsize=9)
    save_fig(fig, "scaling_loglog.png", out, figures)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.semilogy([r["n"] for r in ex_rows], [r["time"] for r in ex_rows], "o-")
    ax.set_xlabel("number of candidates n")
    ax.set_ylabel("exact DP time (s)")
    ax.set_title("Exact subset DP, O(2^n n^2)", fontsize=10)
    ax.grid(alpha=0.3, which="both")
    save_fig(fig, "exact_scaling.png", out, figures)
    return {"rows": rows, "slopes": slopes, "ex_rows": ex_rows}


def profile(cfg, chosen, out, sc_rows):
    sc, tau, lam = cfg["scaling"], cfg["tau"], chosen["lam"]
    n = max(n for n in sc["n_cands"] if n <= 800)
    s = scene(cfg, sc["seed"], n)
    aco_kw = dict(chosen["aco"], n_ants=sc["aco_ants"], n_iter=sc["aco_iter"])
    text = [f"Profile on |V| = {s.Vis.shape[1]} (n_cands {n}), {LABEL}\n"]
    top = []
    for name, fn in (("dagreedy", lambda: distance_aware_greedy(s.Vis, s.areas, tau, s.D, lam=lam)),
                     ("aco", lambda: aco_joint(s.Vis, s.areas, tau, s.D, seed=sc["seed"], **aco_kw))):
        pr = cProfile.Profile()
        pr.enable()
        fn()
        pr.disable()
        buf = io.StringIO()
        ps = pstats.Stats(pr, stream=buf).sort_stats("cumulative")
        ps.print_stats(12)
        text.append(f"=== {name} (top 12 by cumulative time) ===\n{buf.getvalue()}")
        ent = sorted(ps.stats.items(), key=lambda kv: -kv[1][3])[:3]
        top.append((name, [(f"{k[2]} ({Path(k[0]).name}:{k[1]})", v[3]) for k, v in ent]))
    (out / "profile.txt").write_text("\n".join(text))
    print("Profile done", flush=True)
    return top


# ---------------------------------------------------------------- report
def write_summary(cfg, args, out, chosen, e1, e2, e3, e4, e5, top, env):
    tau = cfg["tau"]
    L = []
    nseeds = len(cfg["tuning_seeds"])
    L.append(f"# TV5 study summary{' (QUICK smoke test, not for the report)' if args.quick else ''}\n")
    L.append(f"Config `{args.config}`, report seeds 0..{cfg['report_seeds'] - 1}, tuning seeds {cfg['tuning_seeds'][0]}.."
             f"{cfg['tuning_seeds'][-1]}, nominal n_cands {cfg['n_cands']} (median |V| = {e3['V']['median']:.0f}), tau {tau}, "
             f"commit {env['git_commit']}, date {env['date']}.\n")
    L.append(f"All results use a {LABEL}; they show how the methods behave, they are not the final numbers. "
             "The ACO variants compared in E1 share one budget (n_ants x n_iter evaluations); the greedy methods are single deterministic passes, "
             "so ACO uses far more time than they do (see the time table in E3). "
             "Groups: greedy2p and dagreedy are one-pass constructions (equal cost); aco and aco_nophero share an equal "
             "evaluation budget (n_ants x n_iter, same seeds). Any claim across the two groups must mention the time difference. "
             "Differences `a - b` below are paired by instance; negative means `a` is better (shorter).\n")

    ab = cfg["ablation"]
    L.append("## E1 Ablation (tuning seeds only)\n")
    L.append(f"Ranges tried: lam in {ab['lam']}, beta in {ab['beta']} (local_search on), then local_search off at the best beta; "
             f"{nseeds} tuning instances, ACO budget {cfg['aco']['n_ants']} x {cfg['aco']['n_iter']}, seed = instance seed.\n")
    rows = [[L_, med_iqr(e1["lam_stats"][L_][0]), med_iqr(e1["lam_stats"][L_][1], 1)] for L_ in ab["lam"]]
    L.append(md_table(["lam", "length median [q1, q3] (m)", "viewpoints median [q1, q3]"], rows))
    rows = [[b, ls, med_iqr(st)] for (b, ls), st in e1["aco_stats"].items()]
    L.append(md_table(["beta", "local_search", "ACO length median [q1, q3] (m)"], rows))
    if e1["alpha_stats"]:
        rows = [[a, med_iqr(st)] for a, st in e1["alpha_stats"].items()]
        L.append(f"alpha ablation at beta = {e1['beta_star']}, local_search = {e1['ls_star']} (same budget; alpha = 0 ignores the "
                 "pheromone, a randomised multi-start of the same construction + local search). alpha is kept at 1.0 in the "
                 "chosen ACO; alpha = 0 is the `aco_nophero` baseline.\n")
        L.append(md_table(["alpha", "ACO length median [q1, q3] (m)"], rows))
    L.append(f"**Chosen: lam = {e1['lam_star']}, beta = {e1['beta_star']}, local_search = {e1['ls_star']}** "
             "(smallest median length on the tuning seeds; written to `chosen.json`).\n")
    if e1["lam_star"] == max(ab["lam"]):
        L.append(f"WARN: the best lam ({e1['lam_star']}) is the largest value tried; the range was extended once and not "
                 "further, so lam may be larger still.\n")

    L.append("## E2 Optimality gap on small instances (exact)\n")
    g = cfg["gap"]
    L.append(f"{len(e2['rows'])} instances, box {g['size']}, {g['n_cands']} candidates, tau = {g['tau_factor']} x coverable; "
             f"{e2['skipped']} skipped (joint optimum length 0). gap% = 100 (L - L_joint) / L_joint. "
             "`exact two-phase` is the best two-phase answer (minimum set cover, then optimal tour), i.e. the "
             "decomposition error is a lower bound for any two-phase method.\n")
    rows = [[m, f(np.median(v), 2), f(np.percentile(v, 75) - np.percentile(v, 25), 2), f(np.max(v), 2),
             f"{sum(1 for x in v if x < 1e-9)}/{len(v)}"] for m, v in e2["gaps"].items()]
    L.append(md_table(["method", "median gap %", "IQR %", "max gap %", "at optimum"], rows))
    kj = np.median([r["k_joint"] for r in e2["rows"]])
    kt = np.median([r["k_two_phase_exact"] for r in e2["rows"]])
    L.append(f"Median viewpoints: joint optimum {kj:g}, exact two-phase optimum {kt:g}.\n")
    L.append(test_md(e2["tests"]))

    L.append("## E3 Main comparison (report instances)\n")
    for q, unit in (("length", "m"), ("viewpoints", ""), ("time", "s")):
        rows = []
        for m in METHODS:
            s = summarize(e3["col"][m][q])
            nd = 1 if q == "viewpoints" else 4 if q == "time" else 3
            rows.append([m, med_iqr(s, nd), f(s["iqr"], nd), f(s["mean"], nd), f"+-{f(s['ci95'], nd)}"])
        L.append(f"{q} ({unit})\n" if unit else f"{q}\n")
        L.append(md_table(["method", "median [q1, q3]", "IQR", "mean", "95% CI"], rows))
    L.append(test_md(e3["tests"]))

    rb = cfg["robustness"]
    L.append("## E4 ACO robustness\n")
    L.append(f"ACO with seeds 0..{rb['seeds'] - 1} on each instance; dagreedy and greedy2p are deterministic, so the test is a "
             "one-sample Wilcoxon of (aco - deterministic) against 0.\n")
    rows = []
    for inst, (s, det) in e4["summ"].items():
        rows.append([inst, med_iqr(s), f(s["min"]), f(s["max"]), f(det["dagreedy"]), f(det["greedy2p"])])
    L.append(md_table(["instance", "ACO median [q1, q3]", "min", "max", "dagreedy", "greedy2p"], rows))
    L.append(test_md(e4["tests"]))

    sc = cfg["scaling"]
    L.append("## E5 Scaling\n")
    L.append(f"Scene seed {sc['seed']}; dagreedy (lam = {chosen['lam']}) and ACO ({sc['aco_ants']} ants x {sc['aco_iter']} "
             "iterations, reported per ant); times are the median of 3 runs, scene construction excluded. Peak memory from "
             "a separate tracemalloc run of the algorithm only (scene, Vis and D are built before tracing, so excluded). "
             "A fitted time slope below the theoretical one means fixed Python overhead still dominates at these sizes.\n")
    rows = [[r["V"], r["F"], r["nnz"], r["S"], f(r["t_dagreedy"], 4), f(r["t_aco_per_ant"], 5), r["insertion_evals"],
             r["gain_updates"], r["steps"], f(r["mem_dagreedy_mb"], 1), f(r["mem_aco_mb"], 1)] for r in e5["rows"]]
    L.append(md_table(["|V|", "|F|", "nnz", "|S|", "dagreedy (s)", "ACO per ant (s)", "insertion_evals", "gain_updates",
                       "ACO steps", "dagreedy MB", "ACO MB"], rows))
    sl = e5["slopes"]
    L.append("Log-log slopes against |V| (np.polyfit on logs):\n")
    L.append(md_table(["quantity", "fitted slope", "theory"], [
        ["dagreedy time", f(sl["t_dagreedy"], 2), "about 1 if |S| stays roughly constant: O(nnz + |V||S|^2)"],
        ["ACO time per ant", f(sl["t_aco_per_ant"], 2),
         "1 for construction O(nnz touched + |S||V|); pheromone update O(|V|^2) per iteration pushes it toward 2"],
        ["dagreedy insertion_evals (counter)", f(sl["insertion_evals"], 2), "|V| |S|^2 with |S| roughly constant: about 1"],
        ["dagreedy gain_updates (counter)", f(sl["gain_updates"], 2), "O(nnz): about 1"],
        ["ACO steps per ant (counter)", f(sl["steps_per_ant"], 2), "about 0 (steps = |S| per ant, each step costs O(|V|))"],
        ["nnz(Vis)", f(sl["nnz"], 2), "about 1 (each candidate sees a bounded patch)"],
        ["|S| (greedy plan size)", f(sl["S"], 2), "about 0 if the plan size saturates"],
        ["dagreedy peak memory (beyond D and Vis)", f(sl["mem_dagreedy_mb"], 2), "about 1: O(|V| + |F|) extra"],
        ["ACO peak memory (beyond D and Vis)", f(sl["mem_aco_mb"], 2), "about 2: the pheromone matrix is |V|^2"]]))
    L.append("Exact DP (box " + str(g["size"]) + ", median of 3 runs); theory ratio between rows = "
             "2^(n_k - n_{k-1}) (n_k / n_{k-1})^2 = 4 ((n+2)/n)^2 for n -> n+2, from O(2^n n^2).\n")
    tr = [r["ratio"] for r in e5["ex_rows"] if r["ratio"] != ""]
    xr = [r["transitions_ratio"] for r in e5["ex_rows"] if r["transitions_ratio"] != ""]
    if tr:
        mt, mx = float(np.mean(tr)), float(np.mean(xr))
        L.append(f"Measured mean time ratio {mt:.2f} against mean transitions ratio {mx:.2f}"
                 + (", consistent with per-mask overhead dominating (2^n masks, vectorised n^2 inner work).\n"
                    if abs(mt - 4) < abs(mt - mx) else ".\n"))
    rows = [[r["n"], f(r["time"], 4), r["dp_states"], r["transitions"],
             f(r["ratio"], 2) if r["ratio"] != "" else "", f(r["theory_ratio"], 2) if r["theory_ratio"] != "" else "",
             f(r["transitions_ratio"], 2) if r["transitions_ratio"] != "" else ""] for r in e5["ex_rows"]]
    L.append(md_table(["n", "time (s)", "dp_states", "transitions", "time ratio", "theory ratio", "transitions ratio"], rows))

    L.append("## Profile\n")
    L.append("Top 3 functions by cumulative time (full top 12 in `profile.txt`):\n")
    for name, ent in top:
        L.append(f"- {name}: " + "; ".join(f"{n} {t:.3f}s" for n, t in ent))
    L.append("\n## Environment\n")
    L.append("```\n" + json.dumps({k: v for k, v in env.items() if k != "config"}, indent=1) + "\n```\n")
    path = out / "summary.md"
    path.write_text("\n".join(L))
    return path


def test_md(tests) -> str:
    rows = [[t["experiment"], t["a"], t["b"], t["n"], f(t["median_diff"], 4), f(t["statistic"], 1),
             f"{t['p']:.4g}", f"{t['p_holm']:.4g}", "yes" if t["significant"] else "no"] for t in tests]
    return "Wilcoxon signed-rank (two-sided), Holm-corrected within each family:\n\n" + md_table(
        ["family", "a", "b", "n", "median(a-b)", "W", "p", "p Holm", "significant at 0.05"], rows)


def git_commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m extensions.study")
    ap.add_argument("--config", required=True)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    cfg = json.loads(Path(args.config).read_text())
    out, figures = Path(cfg["out"]), Path(cfg["figures"])
    if args.quick:
        cfg["tuning_seeds"] = cfg["tuning_seeds"][:3]
        cfg["report_seeds"] = 3
        cfg["gap"]["seeds"] = 3
        cfg["robustness"]["seeds"] = 3
        cfg["scaling"]["n_cands"] = [100, 200, 400]
        cfg["scaling"]["exact_n"] = [8, 10, 12]
        cfg["aco"]["n_iter"] = 5
        out, figures = Path(str(out) + "_quick"), None
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    chosen, e1 = e1_ablation(cfg, out, figures)
    e2 = e2_gap(cfg, chosen, out, figures)
    e3 = e3_compare(cfg, chosen, out, figures)
    e4 = e4_robustness(cfg, chosen, out)
    e5 = e5_scaling(cfg, chosen, out, figures)
    top = profile(cfg, chosen, out, e5["rows"])

    tests = e2["tests"] + e3["tests"] + e4["tests"]
    write_csv(out / "tests.csv", tests)
    env = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
           "matplotlib": matplotlib.__version__, "platform": platform.platform(), "processor": platform.processor(),
           "cpu_count": os.cpu_count(), "git_commit": git_commit(), "date": date.today().isoformat(),
           "config": cfg}
    (out / "env.json").write_text(json.dumps(env, indent=2))
    path = write_summary(cfg, args, out, chosen, e1, e2, e3, e4, e5, top, env)
    print(f"total wall time {time.perf_counter() - t0:.1f}s")
    print(f"summary: {path.resolve()}")


if __name__ == "__main__":
    main()
