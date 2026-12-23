"""Set cover study of TV2: optimality gap, ablation (tau, theta, |V|, prune), scaling, ILP limits.

    python -m setcover.study [gap|ablation|scaling|ilp_limits|all] [--config configs/setcover_study.json]

Writes raw CSVs and env.json to the "out" folder of the config (default results/tv2); tables and
figures come from `python -m setcover.study_report`. Instances on the L / U blocks use the
stand-in visibility of setcover/standin_geometry.py, so these runs check the solvers; they are
not pipeline results until rerun on the Vis matrices of geometry/.
"""
from __future__ import annotations

import json
import platform
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import csv
import scipy

from setcover import SetCoverInstance, GREEDY_VARIANTS, greedy_lazy, prune_redundant, solve_ilp, solve_lp
from setcover.standin_geometry import extruded_mesh, sample_viewpoints, visibility_matrix, facade_disk_instance

CONFIG = {"out": "results/tv2", "seeds": 30, "meshes": ["L", "U"],
          "defaults": {"m": 200, "theta": 60.0, "tau": 1.0},
          "gap_taus": [1.0, 0.95], "tau_levels": [0.80, 0.90, 0.95, 0.98, 1.0],
          "theta_levels": [30.0, 45.0, 60.0, 75.0], "V_levels": [50, 100, 200, 400, 800]}
OUT = Path(CONFIG["out"])
SEEDS = list(range(CONFIG["seeds"]))
DEFAULT = dict(CONFIG["defaults"])


def write_csv(rows, path):
    """Rows may have different keys (each greedy variant has its own counters): use their union."""
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, restval="")
        w.writeheader()
        w.writerows(rows)


def harmonic(d):
    return float(np.sum(1.0 / np.arange(1, d + 1)))


def build(mesh_name, seed, m, theta):
    mesh = extruded_mesh(mesh_name)
    rng = np.random.default_rng(seed)
    P, D = sample_viewpoints(mesh, m, rng)
    vis = visibility_matrix(mesh, P, D, theta_deg=theta)
    return SetCoverInstance(vis, mesh.area), mesh


def one_run(args):
    exp, level, mesh_name, seed, m, theta, tau = args
    inst, mesh = build(mesh_name, seed, m, theta)
    g = greedy_lazy(inst, tau)
    gc = greedy_lazy(inst, tau, weights="count") if tau >= 1.0 else g
    pruned, removed = prune_redundant(inst, g.selected, tau)
    ilp = solve_ilp(inst, tau, time_limit=120)
    lp = solve_lp(inst, tau)
    delta = int(np.diff(inst.vis.indptr).max())
    return dict(exp=exp, level=level, mesh=mesh_name, seed=seed, m=m, theta=theta, tau=tau,
                n_faces=inst.n, nnz=inst.nnz, delta=delta, H_delta=harmonic(delta),
                coverable_frac=inst.coverable_area() / mesh.area.sum(),
                k_greedy=g.k, k_greedy_count=gc.k, k_prune=len(pruned), k_ilp=ilp.objective, ilp_status=ilp.status,
                ilp_bound=ilp.bound, lp=lp.bound,
                t_greedy=g.runtime_s, t_ilp=ilp.runtime_s, t_lp=lp.runtime_s,
                heap_pops=g.counters["heap_pops"], gain_evals=g.counters["gain_evals"],
                naive_evals=g.k * inst.m,
                cov_greedy=g.covered_fraction)


def jobs_gap():
    return [("gap", f"{mesh}-tau{tau}", mesh, s, DEFAULT["m"], DEFAULT["theta"], tau)
            for mesh in CONFIG["meshes"] for tau in CONFIG["gap_taus"] for s in SEEDS]


def jobs_ablation():
    J = []
    for mesh in CONFIG["meshes"]:
        for tau in CONFIG["tau_levels"]:
            J += [("tau", tau, mesh, s, DEFAULT["m"], DEFAULT["theta"], tau) for s in SEEDS]
        for th in CONFIG["theta_levels"]:
            J += [("theta", th, mesh, s, DEFAULT["m"], th, 1.0) for s in SEEDS]
        for m in CONFIG["V_levels"]:
            J += [("V", m, mesh, s, m, DEFAULT["theta"], 1.0) for s in SEEDS]
    return J


def run_pool(jobs, name):
    with Pool() as pool:
        rows = pool.map(one_run, jobs, chunksize=4)
    write_csv(rows, OUT / f"{name}.csv")
    return rows


def scaling():
    """Single process, timings are medians of 3 seeds."""
    rows = []
    sizes = [1000, 2000, 4000, 8000, 16000, 32000, 64000, 128000]
    for n in sizes:
        for seed in range(3):
            rng = np.random.default_rng(seed)
            vis, area = facade_disk_instance(n, n // 4, radius=4.0, rng=rng)
            inst = SetCoverInstance(vis, area)
            for name, fn in GREEDY_VARIANTS.items():
                if name == "naive" and n > 16000:
                    continue
                r = fn(inst, 1.0)
                rows.append(dict(n=n, m=inst.m, nnz=inst.nnz, seed=seed, method=name,
                                 k=r.k, time=r.runtime_s, **{f"c_{k}": v for k, v in r.counters.items()}))
            print(n, seed, flush=True)
    write_csv(rows, OUT / "scaling.csv")
    return rows


def ilp_limits():
    """Where does the exact ILP stop being practical? Facade family, tau = 1, 60 s limit."""
    rows = []
    for n in [500, 1000, 2000, 8000, 32000]:
        for seed in range(3):
            vis, area = facade_disk_instance(n, n // 4, radius=4.0, rng=np.random.default_rng(seed))
            inst = SetCoverInstance(vis, area)
            g = greedy_lazy(inst, 1.0)
            ilp = solve_ilp(inst, 1.0, time_limit=30)
            lp = solve_lp(inst, 1.0)
            rows.append(dict(n=n, m=inst.m, seed=seed, k_greedy=g.k, t_greedy=g.runtime_s,
                             k_ilp=ilp.objective, ilp_bound=ilp.bound, ilp_status=ilp.status,
                             t_ilp=ilp.runtime_s, lp=lp.bound, t_lp=lp.runtime_s))
            print(rows[-1], flush=True)
    write_csv(rows, OUT / "ilp_limits.csv")


def env_info():
    try:
        commit = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        commit = "uncommitted"
    cpu = ""
    try:
        cpu = [l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")][0]
    except Exception:
        pass
    import os
    return dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                platform=platform.platform(), cpu=cpu, cores=os.cpu_count(),
                commit=commit, date=time.strftime("%Y-%m-%d"),
                config=CONFIG,
                camera=dict(fov_deg=90, d_min=1.0, d_max=8.0, offset=[3.0, 6.0]),
                meshes={k: int(len(extruded_mesh(k).area)) for k in CONFIG["meshes"]})


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="?", default="all", choices=["gap", "ablation", "scaling", "ilp_limits", "all"])
    ap.add_argument("--config", default=None, help="JSON file with out, seeds, defaults")
    args = ap.parse_args()
    if args.config:
        CONFIG.update(json.load(open(args.config)))
        OUT = Path(CONFIG["out"])
        SEEDS = list(range(CONFIG["seeds"]))
        DEFAULT = dict(CONFIG["defaults"])
    OUT.mkdir(parents=True, exist_ok=True)
    what = args.what
    json.dump(env_info(), open(OUT / "env.json", "w"), indent=2)
    if what in ("gap", "all"):
        run_pool(jobs_gap(), "gap")
    if what in ("ablation", "all"):
        run_pool(jobs_ablation(), "ablation")
    if what in ("scaling", "all"):
        scaling()
    if what in ("ilp_limits", "all"):
        ilp_limits()
