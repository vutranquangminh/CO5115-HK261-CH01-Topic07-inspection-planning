"""TV5 study on the real modules and benchmark meshes: joint methods against the two-phase pipeline.

Usage: python -m extensions.real_study --config configs/tv5_real_study.json [--workers 6]
       python -m extensions.real_study --config configs/tv5_density_study.json
       python -m extensions.real_study --config configs/tv5_real_study.json --animate solarPlant

Every method on one (mesh, candidate seed) gets the same candidates, Vis and D (D over all candidates), and the
same target: tau times the coverable area, the convention of setcover/. Randomised methods all evaluate
n_ants * n_iter plans. Parameters are chosen on the tuning mesh only. A config with "lkh" options adds the ILP + LKH
pipeline and needs LKH_BIN. A config with "chosen" parameters skips R1 and "stages" selects the experiments to run.

- R1 tuning: lam, then beta, rho, alpha of the ACO, one after the other
- R2 main comparison: report meshes x candidate seeds, one run per method, tests paired by candidate seed
- R3 fixed instance (candidate seed 0 of each report mesh): solver seeds, and ACO convergence
- R4 gap to the exact joint optimum on small instances
- R5 scaling of time and counters with |V| on the tuning mesh (timed alone, not in the worker pool)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")  # one thread per worker process

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats as sps  # noqa: E402

from experiments.runner import default_stages, environment_info, prepare_instance  # noqa: E402
from experiments.stats import holm, summarize, wilcoxon_signed_rank  # noqa: E402
from extensions import aco_joint, coverage, distance_aware_greedy, exact_small, tour_length, two_opt  # noqa: E402
from extensions.study import md_table, save_fig, write_csv  # noqa: E402
from setcover import set_cover  # noqa: E402
from tsp import solve_tour  # noqa: E402

DETERMINISTIC = ["greedy2p", "ilp2opt", "ilp_lkh", "dagreedy"]  # LKH: one run per instance, fixed seed
RANDOMISED = ["ilp_restart", "aco", "aco_nophero"]
METHODS = DETERMINISTIC + RANDOMISED
PAIRS = [("dagreedy", "greedy2p"), ("dagreedy", "ilp2opt"), ("dagreedy", "ilp_lkh"), ("aco", "ilp2opt"),
         ("aco", "ilp_lkh"), ("aco", "ilp_restart"), ("aco", "dagreedy"), ("aco", "aco_nophero"), ("aco_nophero", "ilp_restart")]


def active(names: list[str], chosen: dict) -> list[str]:
    """The methods to run: ilp_lkh only when the config gives LKH options."""
    return [m for m in names if m != "ilp_lkh" or chosen.get("lkh")]


def largest_component(D: np.ndarray) -> np.ndarray:
    """Candidates of the largest mutually reachable group; the UAV cannot fly to the others in the same tour."""
    finite = np.isfinite(D)
    return np.flatnonzero(finite[finite.sum(axis=1).argmax()])


def load_instance(cfg: dict, mesh_cfg: dict, seed: int, n: int | None = None):
    """(Instance, D, coverable fraction of the area) over the reachable candidates. D is cached under <out>/cache."""
    if n:  # an explicit size overrides the density rule, where n is only the minimum
        cfg = dict(cfg, candidates={"n": n, "mode": cfg["candidates"]["mode"]})
    stages = default_stages()
    inst = prepare_instance(mesh_cfg, seed, cfg, stages)
    key = hashlib.sha256(json.dumps([cfg["voxels"], cfg["distance"], mesh_cfg], sort_keys=True).encode()).hexdigest()[:8]
    pos = inst.cands[:, :3]
    path = Path(cfg["out"]) / "cache" / f"D_{mesh_cfg['name']}_{len(pos)}_{seed}_{key}.npz"
    if path.is_file() and np.array_equal(np.load(path)["pos"], pos):
        D = np.load(path)["D"]
    else:
        D = stages["distance_matrix"](pos, inst.voxels, allow_unreachable=True, **cfg["distance"])
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(path, D=D, pos=pos)
    keep = largest_component(D)
    inst.cands, inst.vis, D = inst.cands[keep], inst.vis[:, keep], D[np.ix_(keep, keep)]
    seen = np.asarray(inst.vis.sum(axis=1)).ravel() > 0
    return inst, D, float(inst.areas[seen].sum() / inst.areas.sum())


def restart_tour(D: np.ndarray, sel: list[int], runs: int, seed: int, counters: dict) -> list[int]:
    """Best of `runs` 2-opt descents on the fixed set `sel`, from randomised nearest-neighbour tours (3 nearest)."""
    rng = np.random.default_rng(seed)
    sub, k = D[np.ix_(sel, sel)], len(sel)
    best, best_len = list(range(k)), np.inf
    for _ in range(runs):
        cur = int(rng.integers(k))
        tour, left = [cur], np.ones(k, dtype=bool)
        left[cur] = False
        while len(tour) < k:
            near = np.argsort(np.where(left, sub[cur], np.inf), kind="stable")[:min(3, k - len(tour))]
            cur = int(rng.choice(near))
            left[cur] = False
            tour.append(cur)
        tour = two_opt(sub, tour, counters)
        length = tour_length(sub, tour)
        if length < best_len:
            best, best_len = tour, length
    counters["plans"] = runs
    return [sel[i] for i in best]


def solve(method: str, inst, D, reach: float, tau: float, chosen: dict, seed: int) -> dict:
    """Run one method; tau is relative to the coverable area `reach`."""
    vis, areas, aco = inst.vis, inst.areas, chosen["aco"]
    c: dict = {}
    t0 = time.perf_counter()
    if method in ("greedy2p", "dagreedy"):
        lam = 0.0 if method == "greedy2p" else chosen["lam"]
        plan = distance_aware_greedy(vis, areas, tau * reach, D, lam=lam, counters=c)
    elif method in ("ilp2opt", "ilp_lkh", "ilp_restart"):
        sel = [int(v) for v in set_cover(vis, areas, tau, "ilp", counters=c)]
        if method == "ilp2opt":
            plan = [sel[i] for i in solve_tour(D[np.ix_(sel, sel)], "2opt", counters=c)]
        elif method == "ilp_lkh":
            plan = [sel[i] for i in solve_tour(D[np.ix_(sel, sel)], "lkh", counters=c, **chosen["lkh"])]
        else:
            plan = restart_tour(D, sel, aco["n_ants"] * aco["n_iter"], seed, c)
    else:
        kw = dict(aco, alpha=0.0) if method == "aco_nophero" else aco
        plan = aco_joint(vis, areas, tau * reach, D, seed=seed, counters=c, **kw)
    seconds = time.perf_counter() - t0
    row = {"method": method, "length": tour_length(D, plan), "viewpoints": len(plan),
           "coverage": coverage(vis, areas, plan), "coverable": reach, "V": len(D), "time": seconds,
           "plan": plan}
    row.update({f"cnt_{k}": v for k, v in c.items()})
    if row["coverage"] < tau * reach - 1e-6:
        raise RuntimeError(f"{method}: plan misses the coverage target")
    return row


# ---------------------------------------------------------------- jobs (one process each)
def job_prepare(cfg, mesh, seed, n):
    load_instance(cfg, mesh, seed, n)


def job_tune(cfg, seed, method, chosen):
    inst, D, reach = load_instance(cfg, cfg["tuning"]["mesh"], seed)
    r = solve(method, inst, D, reach, cfg["tau"], chosen, seed)
    return {k: r[k] for k in ("length", "viewpoints", "time")}


def job_main(cfg, mesh, seed, chosen):
    inst, D, reach = load_instance(cfg, mesh, seed)
    return [{"mesh": mesh["name"], "seed": seed, **solve(m, inst, D, reach, cfg["tau"], chosen, seed)}
            for m in active(METHODS, chosen)]


def job_fixed(cfg, mesh, seed, chosen):
    """One solver seed on candidate seed 0; the ACO also at shorter runs (same seed = same prefix of the search)."""
    inst, D, reach = load_instance(cfg, mesh, 0)
    rows = []
    for m in RANDOMISED:
        for it in (cfg["convergence_iters"] if m.startswith("aco") else [chosen["aco"]["n_iter"]]):
            ch = dict(chosen, aco=dict(chosen["aco"], n_iter=it))
            rows.append({"mesh": mesh["name"], "seed": seed, "n_iter": it,
                         **solve(m, inst, D, reach, cfg["tau"], ch, seed)})
    return rows


def job_gap(cfg, mesh, seed, chosen):
    g = cfg["gap"]
    inst, D, reach = load_instance(cfg, mesh, seed, g["n"])
    ex = exact_small(inst.vis, inst.areas, g["tau"] * reach, D)
    base = {"mesh": mesh["name"], "seed": seed, "joint": ex["joint"]["length"], "k_joint": len(ex["joint"]["order"])}
    rows = [dict(base, method="exact2p", length=ex["two_phase"]["length"], viewpoints=ex["two_phase"]["k"])]
    for m in active(METHODS, chosen):
        r = solve(m, inst, D, reach, g["tau"], chosen, seed)
        rows.append(dict(base, method=m, length=r["length"], viewpoints=r["viewpoints"]))
    return rows


# ---------------------------------------------------------------- experiments
def tune(cfg, pool) -> tuple[dict, list[dict]]:
    """Coordinate-wise search on the tuning mesh; ties go to the earlier value of the grid."""
    chosen = {"lam": 1.0, "aco": dict(cfg["aco"]), "lkh": cfg.get("lkh")}
    seeds, rows = cfg["tuning"]["seeds"], []

    def score(param, value, method, ch):
        res = list(pool.map(job_tune, *zip(*[(cfg, s, method, ch) for s in seeds])))
        rows.extend({"param": param, "value": value, "seed": s, **r} for s, r in zip(seeds, res))
        return float(np.median([r["length"] for r in res]))

    lam = {v: score("lam", v, "dagreedy", dict(chosen, lam=v)) for v in cfg["grid"]["lam"]}
    chosen["lam"] = min(lam, key=lam.get)
    for p in ("beta", "rho", "alpha"):
        res = {v: score(p, v, "aco", dict(chosen, aco=dict(chosen["aco"], **{p: v}))) for v in cfg["grid"][p]}
        chosen["aco"][p] = min(res, key=res.get)
    # reference points, not candidates for selection
    score("alpha", 0.0, "aco_nophero", chosen)
    score("local_search", False, "aco", dict(chosen, aco=dict(chosen["aco"], local_search=False)))
    return chosen, rows


def rank_biserial(a, b) -> float:
    """Matched-pairs rank-biserial correlation of a - b; -1 means a is smaller on every untied pair."""
    d = np.asarray(a, float) - np.asarray(b, float)
    d = d[~np.isclose(d, 0)]
    if len(d) == 0:
        return 0.0
    r = sps.rankdata(np.abs(d))
    return float((r[d > 0].sum() - r[d < 0].sum()) / r.sum())


def add_holm(rows: list[dict]) -> list[dict]:
    for r, p in zip(rows, holm([r["p"] for r in rows])):
        r["p_holm"] = float(p)
    return rows


def paired_tests(rows, metric, meshes, pairs) -> list[dict]:
    """Wilcoxon signed-rank paired by candidate seed; Holm over all meshes and pairs of the metric."""
    out = []
    for mesh in meshes:
        x = {m: np.array([r[metric] for r in rows if r["mesh"] == mesh and r["method"] == m], float)
             for m in {m for pair in pairs for m in pair}}
        for a, b in pairs:
            w, p = wilcoxon_signed_rank(x[a], x[b])
            out.append({"test": "wilcoxon", "metric": metric, "mesh": mesh, "a": a, "b": b, "n": len(x[a]),
                        "median_diff": float(np.median(x[a] - x[b])), "effect": rank_biserial(x[a], x[b]),
                        "statistic": w, "p": p})
    return add_holm(out)


def fixed_tests(fixed, main_rows, meshes, chosen, similar_time_iters) -> list[dict]:
    """R3: one-sample Wilcoxon against the deterministic methods, Mann-Whitney between randomised methods.

    The ACO stopped at `similar_time_iters` iterations is also tested against the full ilp_restart run.
    """
    n_iter = chosen["aco"]["n_iter"]
    out = []
    for mesh in meshes:
        x = {m: np.array([r["length"] for r in fixed if (r["mesh"], r["method"], r["n_iter"]) == (mesh, m, n_iter)])
             for m in RANDOMISED}
        for m in active(["ilp2opt", "ilp_lkh", "dagreedy"], chosen):
            det = next(r["length"] for r in main_rows if (r["mesh"], r["seed"], r["method"]) == (mesh, 0, m))
            ref = np.full_like(x["aco"], det)
            w, p = wilcoxon_signed_rank(x["aco"], ref)
            out.append({"test": "wilcoxon one-sample", "metric": "length (fixed)", "mesh": mesh, "a": "aco", "b": m,
                        "n": len(ref), "median_diff": float(np.median(x["aco"]) - det),
                        "effect": rank_biserial(x["aco"], ref), "statistic": w, "p": p})
        short = np.array([r["length"] for r in fixed
                          if (r["mesh"], r["method"], r["n_iter"]) == (mesh, "aco", similar_time_iters)])
        for a, xa, m in (("aco", x["aco"], "ilp_restart"), ("aco", x["aco"], "aco_nophero"),
                         (f"aco, {similar_time_iters} it", short, "ilp_restart")):
            u, p = sps.mannwhitneyu(xa, x[m], alternative="two-sided")
            out.append({"test": "mann-whitney", "metric": "length (fixed)", "mesh": mesh, "a": a, "b": m,
                        "n": len(x[m]), "median_diff": float(np.median(xa) - np.median(x[m])),
                        "effect": float(2 * u / (len(xa) * len(x[m])) - 1), "statistic": float(u),
                        "p": float(p)})
    return add_holm(out)


def scaling(cfg, chosen) -> list[dict]:
    """Median time, counters and traced peak memory of both algorithms against |V| (ACO: 2 iterations)."""
    sc, rows = cfg["scaling"], []
    short = dict(chosen, aco=dict(chosen["aco"], n_iter=2))
    for n in sc["n"]:
        inst, D, reach = load_instance(cfg, cfg["tuning"]["mesh"], sc["seed"], n)
        for m, ch in (("dagreedy", chosen), ("aco", short)):
            rs = [solve(m, inst, D, reach, cfg["tau"], ch, 0) for _ in range(sc["repeats"])]
            tracemalloc.start()
            solve(m, inst, D, reach, cfg["tau"], ch, 0)
            peak = tracemalloc.get_traced_memory()[1] / 2**20
            tracemalloc.stop()
            rows.append({"method": m, "V": n, "F": inst.vis.shape[0], "nnz": int(inst.vis.nnz),
                         "S": rs[0]["viewpoints"], "time": float(np.median([q["time"] for q in rs])), "peak_mb": peak,
                         **{k: v for k, v in rs[0].items() if k.startswith("cnt_")}})
    return rows


# ---------------------------------------------------------------- output
def cell(x, nd=1) -> str:
    s = summarize(x)
    return f"{s['median']:.{nd}f} [{s['q1']:.{nd}f}, {s['q3']:.{nd}f}]"


def col(rows, mesh, method, key) -> np.ndarray:
    return np.array([r.get(key, 0) for r in rows if r["mesh"] == mesh and r["method"] == method], float)


def report(cfg, chosen, tuning, main_rows, fixed, gap, scale, tests, out, figs) -> None:
    """summary.md and the figures; experiments that did not run are left out."""
    methods, prefix = active(METHODS, chosen), cfg.get("figure_prefix", "real")
    meshes, its = [m["name"] for m in cfg["report_meshes"]], cfg.get("convergence_iters")
    each = [(me, m) for me in meshes for m in methods]
    md = ["# TV5 real-mesh study", f"Chosen on the tuning mesh: `{json.dumps(chosen)}`"]
    rows = []
    for key in dict.fromkeys((r["param"], r["value"]) for r in tuning):
        sel = [r for r in tuning if (r["param"], r["value"]) == key]
        rows.append([*key, cell([r["length"] for r in sel], 2), cell([r["viewpoints"] for r in sel])])
    if tuning:
        md += ["## R1 tuning", md_table(["parameter", "value", "length (m)", "viewpoints"], rows)]

    md.append("## R2 main comparison, median [q1, q3]")
    md.append(md_table(["mesh", "method", "length (m)", "viewpoints", "coverage of total (%)", "time (s)"],
                       [[me, m, cell(col(main_rows, me, m, "length")), cell(col(main_rows, me, m, "viewpoints")),
                         cell(100 * col(main_rows, me, m, "coverage")), cell(col(main_rows, me, m, "time"), 4)]
                        for me, m in each]))
    md.append("coverable area (% of total): " + "; ".join(
        f"{me} {cell(100 * col(main_rows, me, 'aco', 'coverable'))}" for me in meshes))
    md.append("reachable candidates, min to max: " + "; ".join(
        f"{me} {min(v):.0f} to {max(v):.0f}" for me in meshes for v in [col(main_rows, me, "aco", "V")]))
    cnt = ["insertion_evals", "gain_updates", "steps", "ants", "plans", "pruned", "two_opt_evals", "two_opt_moves"]
    md.append(md_table(["mesh", "method (median counters)", *cnt],
                       [[me, m, *[f"{np.median(col(main_rows, me, m, 'cnt_' + k)):.0f}" for k in cnt]]
                        for me, m in each]))
    status = [r["cnt_ilp_status"] for r in main_rows if r["method"] == "ilp2opt"]
    md.append("ILP status over the instances: " + ", ".join(f"{s} {status.count(s)}" for s in sorted(set(status))))
    md += ["## Tests", md_table(
        ["metric", "mesh", "a", "b", "test", "n", "median a-b", "effect", "p", "p Holm"],
        [[r["metric"], r["mesh"], r["a"], r["b"], r["test"], r["n"], f"{r['median_diff']:.2f}", f"{r['effect']:.2f}",
          f"{r['p']:.2e}", f"{r['p_holm']:.2e}"] for r in tests])]

    if fixed:
        md.append(f"## R3 fixed instance (candidate seed 0), {cfg['solver_seeds']} solver seeds")
        final = [r for r in fixed if r["n_iter"] == chosen["aco"]["n_iter"]]
        seed0 = [r for r in main_rows if r["seed"] == 0]
        md.append(md_table(["mesh", *methods],
                           [[me, *[f"{col(seed0, me, m, 'length')[0]:.1f}" for m in active(DETERMINISTIC, chosen)],
                             *[cell(col(final, me, m, "length")) for m in RANDOMISED]] for me in meshes]))
        conv = {(me, m): np.array([np.percentile(col([r for r in fixed if r["n_iter"] == i], me, m, "length"), [25, 50, 75])
                                   for i in its]) for me in meshes for m in ("aco", "aco_nophero")}
        md.append(md_table(["mesh", "method", *[f"{i} it" for i in its]],
                           [[*k, *[f"{x:.1f}" for x in q[:, 1]]] for k, q in conv.items()]))

    if gap:
        md.append("## R4 gap to the exact joint optimum (%), instances with a zero-length optimum skipped")
        rows = []
        for me in meshes:
            for m in ["exact2p", *methods]:
                g = np.array([100 * (r["length"] / r["joint"] - 1) for r in gap
                              if (r["mesh"], r["method"]) == (me, m) and r["joint"] > 1e-9])
                if len(g):
                    rows.append([me, m, cell(g, 2), f"{g.max():.2f}", f"{int((g < 1e-6).sum())}/{len(g)}"])
        md.append(md_table(["mesh", "method", "gap % median [q1, q3]", "max", "at optimum"], rows))

    if scale:
        slopes = {}
        for m, qs in (("dagreedy", ("time", "peak_mb", "S", "cnt_insertion_evals", "cnt_gain_updates")),
                      ("aco", ("time", "peak_mb", "cnt_steps"))):
            r = [x for x in scale if x["method"] == m]
            for q in qs:
                slopes[m, q] = np.polyfit(np.log([x["V"] for x in r]), np.log([x[q] for x in r]), 1)[0]
        md += ["## R5 scaling", md_table(
            ["method", "V", "F", "nnz", "S", "time (s)", "peak MB", "counters"],
            [[r["method"], r["V"], r["F"], r["nnz"], r["S"], f"{r['time']:.4f}", f"{r['peak_mb']:.2f}",
              {k[4:]: v for k, v in r.items() if k.startswith("cnt_")}] for r in scale]),
            "log-log slopes: " + ", ".join(f"{m} {q} {v:.2f}" for (m, q), v in slopes.items())]
    (out / "summary.md").write_text("\n\n".join(md) + "\n")

    fig, ax = plt.subplots(1, len(meshes), figsize=(5 * len(meshes), 4), squeeze=False)
    for a, me in zip(ax[0], meshes):
        a.boxplot([col(main_rows, me, m, "length") for m in methods], tick_labels=methods)
        a.set(title=f"{me}, {cfg['report_seeds']} candidate seeds", ylabel="tour length (m)")
        a.tick_params(axis="x", rotation=30)
        a.grid(alpha=0.3, axis="y")
    save_fig(fig, f"{prefix}_compare_box.png", out, figs)

    if fixed:
        fig, ax = plt.subplots(1, len(meshes), figsize=(5 * len(meshes), 4), squeeze=False)
        x = np.array(its) * chosen["aco"]["n_ants"]
        for a, me in zip(ax[0], meshes):
            for m, mk in (("aco", "o"), ("aco_nophero", "s")):
                q = conv[me, m]
                a.plot(x, q[:, 1], marker=mk, label=m)
                a.fill_between(x, q[:, 0], q[:, 2], alpha=0.2)
            a.axhline(np.median(col(final, me, "ilp_restart", "length")), color="k", ls="--", label="ilp_restart (final)")
            a.set(title=f"{me}, candidate seed 0", xlabel="plans evaluated", ylabel="best length (m), median and IQR",
                  xscale="log")
            a.grid(alpha=0.3)
            a.legend()
        save_fig(fig, f"{prefix}_convergence.png", out, figs)

    if scale:
        fig, a = plt.subplots(figsize=(6, 4))
        for m, mk in (("dagreedy", "o"), ("aco", "s")):
            r = [q for q in scale if q["method"] == m]
            a.loglog([q["V"] for q in r], [q["time"] for q in r], marker=mk, label=f"{m}, slope {slopes[m, 'time']:.2f}")
        a.set(xlabel="|V|", ylabel="time (s)", title=f"{cfg['tuning']['mesh']['name']} (aco: 2 iterations)")
        a.grid(alpha=0.3, which="both")
        a.legend()
        save_fig(fig, f"{prefix}_scaling.png", out, figs)


def animate(cfg, mesh_name, out, figs) -> None:
    """GIF and PNG of ilp2opt, dagreedy and aco on candidate seed 0, replaying the plans stored by the study."""
    from viz.animate import animate_plans, plot_plans
    from viz.pipeline_demo import flight_leg

    mesh = next(m for m in cfg["report_meshes"] if m["name"] == mesh_name)
    inst, D, _ = load_instance(cfg, mesh, 0)
    saved = json.loads((out / "plans_seed0.json").read_text())[mesh_name]
    plans = [{"name": m, "order": saved[m]} for m in ("ilp2opt", "dagreedy", "aco")]
    kw = dict(leg=flight_leg(inst.cands, inst.voxels), title=f"{mesh_name}, candidate seed 0")
    animate_plans(inst.mesh, inst.cands, inst.vis, plans, out / f"{mesh_name}_joint.gif", **kw)
    for folder in (out, figs):
        plot_plans(inst.mesh, inst.cands, inst.vis, plans, folder / f"{mesh_name}_joint.png", **kw)
    print({p["name"]: round(tour_length(D, p["order"]), 1) for p in plans})


def run(cfg: dict, workers: int = 6) -> dict:
    """Run every experiment and write the tables and figures."""
    out, figs = Path(cfg["out"]), Path(cfg["figures"])
    out.mkdir(parents=True, exist_ok=True)
    meshes, seeds, tm = cfg["report_meshes"], range(cfg["report_seeds"]), cfg["tuning"]["mesh"]
    names = [m["name"] for m in meshes]
    if tm["name"] in names:
        raise ValueError("the tuning mesh must not be a report mesh")
    stages = cfg.get("stages", ["fixed", "gap", "scaling"])
    t0 = time.perf_counter()

    def log(msg):
        print(f"[{time.perf_counter() - t0:7.1f} s] {msg}", flush=True)

    with ProcessPoolExecutor(workers) as pool:
        def go(fn, args):
            return list(pool.map(fn, *zip(*args)))

        prep = [(cfg, m, s, None) for m in reversed(meshes) for s in seeds]
        if "scaling" in stages:
            prep = [(cfg, tm, cfg["scaling"]["seed"], n) for n in reversed(cfg["scaling"]["n"])] + prep
        if "chosen" not in cfg:
            prep += [(cfg, tm, s, None) for s in cfg["tuning"]["seeds"]]
        go(job_prepare, prep)
        log("instances ready")
        chosen, tuning = (dict(cfg["chosen"], lkh=cfg.get("lkh")), []) if "chosen" in cfg else tune(cfg, pool)
        log(f"parameters: {chosen}")
        main_rows = sum(go(job_main, [(cfg, m, s, chosen) for m in meshes for s in seeds]), [])
        log("R2 done")
        fixed = gap = scale = []
        if "fixed" in stages:
            fixed = sum(go(job_fixed, [(cfg, m, s, chosen) for m in meshes for s in range(cfg["solver_seeds"])]), [])
            log("R3 done")
        if "gap" in stages:
            gap = sum(go(job_gap, [(cfg, m, s, chosen) for m in meshes for s in seeds]), [])
            log("R4 done")
    if "scaling" in stages:
        scale = scaling(cfg, chosen)
        log("R5 done")
    pairs = [p for p in PAIRS if len(active(list(p), chosen)) == 2]
    tests = paired_tests(main_rows, "length", names, pairs) + paired_tests(main_rows, "viewpoints", names, pairs)
    if fixed:
        tests += fixed_tests(fixed, main_rows, names, chosen, cfg["similar_time_iters"])
    (out / "plans_seed0.json").write_text(json.dumps(
        {me: {r["method"]: r["plan"] for r in main_rows if (r["mesh"], r["seed"]) == (me, 0)} for me in names}))
    (out / "chosen.json").write_text(json.dumps(chosen, indent=2))
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    (out / "env.json").write_text(json.dumps({**environment_info(), "commit": commit, "workers": workers,
                                              "config": cfg}, indent=2))
    for name, rows in (("tuning", tuning), ("main", main_rows), ("fixed", fixed), ("gap", gap), ("scaling", scale),
                       ("tests", tests)):
        if not rows:
            continue
        write_csv(out / f"{name}.csv", [{k: v for k, v in r.items() if k != "plan"} for r in rows])
    report(cfg, chosen, tuning, main_rows, fixed, gap, scale, tests, out, figs)
    log(f"wrote {out}/summary.md")
    return {"chosen": chosen, "main": main_rows, "gap": gap, "tests": tests}


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m extensions.real_study")
    ap.add_argument("--config", default="configs/tv5_real_study.json")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--animate", metavar="MESH", help="only render the stored plans of one report mesh")
    args = ap.parse_args()
    cfg = json.loads(Path(args.config).read_text())
    if args.animate:
        animate(cfg, args.animate, Path(cfg["out"]), Path(cfg["figures"]))
    else:
        run(cfg, args.workers)


if __name__ == "__main__":
    main()
