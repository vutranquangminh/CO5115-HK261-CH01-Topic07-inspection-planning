"""TSP on collision-free distances from routing/ (TV4), on TV4's synthetic L-shaped block.

    python -m tsp.routing_study [--seeds 30] [--workers 16] [--out results/tv3]

Scene, viewpoints, voxel size (0.5 m) and UAV radius are those of experiments/routing_study.py,
so D is the matrix TV4's study measures. For each k and seed, the same viewpoints are solved
twice: on D from routing.distance_matrix (A*, smoothing on, metric closure) and on the plain
Euclidean D, so the only difference between the two is the obstacle.

- k = 10, 12, 15: gap to Held-Karp (OPT).
- k = 50, 100, 200: gap to LKH-3 (the reference, not a proven optimum).

Before solving, every routing D is checked: symmetric, finite, and triangle inequality up to
TRI_TOL * max(D). Routing matrices are cached in <out>/routing_D/ (about 6 min per D at
k = 200), so a rerun only solves. Synthetic geometry and random viewpoints: this checks the
TSP solvers on real routing distances, it is not a pipeline result.
"""
from __future__ import annotations

import argparse
import os
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path

import numpy as np

from experiments.routing_study import INFLATE, scene, viewpoints
from routing import build_voxels, distance_matrix, max_triangle_violation
from tsp.study import OPT_TOL, environment, lkh_seed, run, summarize, write_csv

RES = 0.5                     # voxel size of TV4's study
SMALL, LARGE = (10, 12, 15), (50, 100, 200)
METHODS = ["nn", "2opt", "christofides", "doubletree", "lkh"]
TRI_TOL = 1e-9                # relative tolerance of the triangle check (float noise is ~1e-15)


def d_path(out: Path, k: int, seed: int) -> Path:
    # keyed on the grid parameters; routing/ code changes are not seen: delete routing_D/ after them
    return out / "routing_D" / f"D_lblock_res{RES}_inf{INFLATE}_k{k}_s{seed}.npy"


def build_D(job):
    """Routing D for (k, seed), cached; returns its build time and the routing counters."""
    k, seed, out = job
    path = d_path(out, k, seed)
    if path.exists():
        return k, seed, None, {}
    mesh = scene()
    pts = viewpoints(mesh, k, seed)
    grid = build_voxels(mesh, RES, INFLATE).expanded_to(pts)
    c: dict = {}
    t0 = time.perf_counter()
    D = distance_matrix(pts, grid, method="astar", smooth=True, counters=c)
    dt = time.perf_counter() - t0
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, D)
    return k, seed, dt, {x: c[x] for x in ("searched_pairs", "n_snapped", "closure_updates")}


def check_D(D: np.ndarray) -> float:
    """Raise unless D is symmetric, finite and metric; return the worst triangle violation."""
    if not np.isfinite(D).all():
        raise ValueError("D has inf or nan")
    if not np.allclose(D, D.T, rtol=0, atol=1e-9):
        raise ValueError("D is not symmetric")
    v = max_triangle_violation(D)
    if v > TRI_TOL * D.max():
        raise ValueError(f"triangle inequality broken by {v:.3g}")
    return v


def solve(D, k, seed):
    """Lengths of every method and the reference (Held-Karp for small k, LKH otherwise)."""
    L = {m: run(D, m, **lkh_seed(m, seed))[0] for m in METHODS}
    ref = run(D, "heldkarp")[0] if k in SMALL else L["lkh"]
    return L, ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--out", type=Path, default=Path("results/tv3"))
    a = ap.parse_args()
    print(environment(), f"| trimesh {version('trimesh')}", flush=True)
    if not os.environ.get("LKH_BIN"):
        raise SystemExit("LKH_BIN is not set: LKH is the reference for k >= 50")
    seeds = range(a.seeds)
    ks = SMALL + LARGE
    print(f"seeds 0..{a.seeds - 1}; scene: TV4's L-shaped block, res {RES} m, inflate {INFLATE} m, "
          "A* + smoothing + metric closure; the seed draws the viewpoints; start = 0")

    # largest first, so the long jobs do not end up last on one worker
    jobs = [(k, s, a.out) for k in reversed(ks) for s in seeds]
    build = []
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for k, s, dt, c in pool.map(build_D, jobs):
            if dt is not None:
                build.append(dict(k=k, seed=s, time=dt, **c))
    if build:
        write_csv(build, a.out / "routing_build.csv")
        summarize(build, ["k"], ["time", "searched_pairs", "n_snapped"], a.out / "routing_summary_build.csv")

    rows, checks = [], []
    for k in ks:
        for s in seeds:
            D = np.load(d_path(a.out, k, s))
            v = check_D(D)
            P = viewpoints(scene(), k, s)
            E = np.linalg.norm(P[:, None] - P[None], axis=-1)
            iu = np.triu_indices(k, 1)
            checks.append(dict(k=k, seed=s, max_triangle_violation=v, detour=float((D[iu] / E[iu]).mean())))
            for metric, M in (("routing", D), ("euclid", E)):
                L, ref = solve(M, k, s)
                for m, length in L.items():
                    rows.append(dict(k=k, seed=s, metric=metric, method=m, length=length, ref=ref,
                                     ref_kind="heldkarp" if k in SMALL else "lkh", gap=length / ref - 1))
        print(f"  solved k={k}", flush=True)
    write_csv(rows, a.out / "routing_gap.csv")
    write_csv(checks, a.out / "routing_checks.csv")
    print(f"\n== routing_checks: every D symmetric and finite; triangle violation <= {TRI_TOL:g} * max(D) ==")
    for k in ks:
        c = [r for r in checks if r["k"] == k]
        print(f"  k={k:<4d} worst violation {max(r['max_triangle_violation'] for r in c):.2g}   "
              f"mean detour D/Euclid median {np.median([r['detour'] for r in c]):.3f}")

    summarize(rows, ["metric", "k", "method"], ["gap"], a.out / "routing_summary_gap.csv")

    hits = defaultdict(lambda: [0, 0])
    for r in rows:
        hits[r["metric"], r["k"], r["method"]][0] += r["gap"] < OPT_TOL
        hits[r["metric"], r["k"], r["method"]][1] += 1
    hits = [dict(metric=m, k=k, method=x, hits=h, runs=n) for (m, k, x), (h, n) in sorted(hits.items())]
    write_csv(hits, a.out / "routing_opt_hits.csv")
    print(f"\n== routing_opt_hits: runs with gap < {OPT_TOL:g} (Held-Karp for k <= 15, LKH for k >= 50) ==")
    for h in hits:
        print(f"  {h['metric']:8s} k={h['k']:<4d} {h['method']:12s} {h['hits']}/{h['runs']}")

    g = {(r["metric"], r["k"], r["method"], r["seed"]): r["gap"] for r in rows}
    print("\n== routing vs euclid, same viewpoints: median gap (%) ==")
    print("  " + "k".ljust(6) + "".join(f"{m:>26s}" for m in METHODS))
    for k in ks:
        cells = []
        for m in METHODS:
            med = [100 * np.median([g[x, k, m, s] for s in seeds]) for x in ("routing", "euclid")]
            cells.append(f"{med[0]:9.2f} vs {med[1]:6.2f}")
        print(f"  {k:<6d}" + "".join(f"{c:>26s}" for c in cells))


if __name__ == "__main__":
    main()
