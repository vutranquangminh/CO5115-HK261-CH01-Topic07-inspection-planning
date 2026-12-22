"""Bircher loop (sampling variant) on BigBen, against the two-phase pipeline, 30 seeds.

    python -m bircher.bigben [--seeds 30] [--n-iter 8] [--workers 15] [--out results/tv3/bigben]

Real modules: geometry.load_mesh / make_face_sampler / generate_candidates / visibility_matrix
(TV1), setcover.set_cover (TV2), routing.build_voxels / distance_matrix (TV4), tsp.solve_tour.
Per seed:
  - Bircher: one viewpoint per coverable triangle, cost_fn = routing distances (A*), tour by
    LKH (SEED = seed + 1), resampling = best of N_SAMPLES valid samples (not the paper's
    constrained optimisation: a sampling variant).
  - Two-phase: generate_candidates(seed) -> Vis -> greedy set cover of the same triangles
    (tau = 1 of what the candidates see) -> routing distances -> nn, 2opt, christofides,
    doubletree, lkh.

Two workarounds for known bugs of other modules, applied here only (review of 10/12, T3):
  1. BigBen is not watertight (its base is open), so routing's interior fill leaks. The grid
     gets a ground slab (z <= base + 1.37 m) and scipy's binary_fill_holes, which closes the
     interior because the only hole is the base.
  2. Before PR #15, make_face_sampler padded its output with unchecked rows and allowed points
     under the ground. Every sample is still re-checked (above the ground slab, in a free voxel,
     seeing its triangle), kept as a defensive check now that the sampler returns checked rows.
The grid uses routing's conservative=True: a cell is blocked when its centre is within
INFLATE + sqrt(3) * RES = 2.23 m of a solid cell centre, so every free cell keeps a true
clearance of at least INFLATE = 0.5 m. The ground slab is INFLATE + sqrt(3)/2 * RES = 1.37 m
thick. Triangles with no valid sample are dropped and counted.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage

from bircher import bircher_plan
from geometry import generate_candidates, load_mesh, make_face_sampler, visibility_matrix
from routing import build_voxels, distance_matrix
from routing.voxels import VoxelGrid
from setcover import set_cover
from tsp import solve_tour, tour_length
from tsp.routing_study import check_D
from tsp.study import environment, holm, summarize, write_csv

MESH = "data/meshes/BigBen.stl"
RES, INFLATE = 1.0, 0.5            # m; guaranteed clearance INFLATE (conservative grid)
N_SAMPLES = 30                     # resampling candidates per triangle and round
N_CANDIDATES = 1000                # two-phase candidate pool
PROBE = 60                         # draws used to decide whether a triangle is coverable
TOUR_METHODS = ["nn", "2opt", "christofides", "doubletree", "lkh"]

W = {}                             # per-process world, built once by world()


def world():
    if W:
        return W
    m = load_mesh(MESH)
    grid = build_voxels(m, RES, INFLATE, conservative=True)
    lo, hi = m.vertices.min(0), m.vertices.max(0)
    grid = grid.expanded_to(np.array([lo - 12.0, hi + 12.0]))   # d_max = 10 m, all samples inside
    ground = lo[2] + INFLATE + np.sqrt(3) / 2 * RES   # slab thickness 1.37 m
    zc = grid.origin[2] + (np.arange(grid.shape[2]) + 0.5) * RES
    blocked = grid.blocked.copy()
    blocked[:, :, zc <= ground] = True
    filled = ndimage.binary_fill_holes(blocked)
    n_filled, blocked = int(filled.sum() - blocked.sum()), filled
    W.update(mesh=m, ground=ground, n_filled=n_filled,
             grid=VoxelGrid(origin=grid.origin, res=RES, blocked=blocked, inflate=grid.inflate),
             tv1_sampler=make_face_sampler(m))
    return W


def valid(rows, faces):
    """Mask of viewpoints above the ground slab, in a free voxel, that see their triangle."""
    w = world()
    g = w["grid"]
    if len(rows) == 0:
        return np.zeros(0, bool)
    ok = rows[:, 2] > w["ground"]
    idx = g.world_to_index(rows[:, :3])
    inside = np.all((idx >= 0) & (idx < g.shape), axis=1)
    ok &= ~(inside & g.blocked[tuple(np.clip(idx, 0, np.array(g.shape) - 1).T)])
    if ok.any():
        vis = visibility_matrix(w["mesh"], rows[ok])
        sees = np.asarray(vis[np.asarray(faces)[ok], np.arange(ok.sum())]).ravel() > 0
        ok[np.flatnonzero(ok)[~sees]] = False
    return ok


def sample_fn(f, n, rng):
    """Up to n valid viewpoints of triangle f (TV1's sampler, re-checked); at least 1 if any."""
    out = np.zeros((0, 5))
    for _ in range(10):
        rows = world()["tv1_sampler"](f, 2 * n, rng)
        out = np.vstack([out, rows[valid(rows, [f] * len(rows))]])
        if len(out) >= n or (len(out) >= 1 and n > 1):
            break
    for _ in range(10):  # rare faces: 20 draws (n = 1) can miss, so retry with PROBE draws
        if len(out):
            break
        rows = world()["tv1_sampler"](f, PROBE, rng)
        out = rows[valid(rows, [f] * len(rows))]
    if not len(out):
        raise RuntimeError(f"no valid viewpoint for triangle {f} after {20 * n + 10 * PROBE} draws")
    return out[:n]


def coverable_faces():
    """Triangles with at least one valid sample among PROBE draws of TV1's sampler."""
    rng = np.random.default_rng(12345)
    faces = []
    for f in range(len(world()["mesh"].faces)):
        rows = world()["tv1_sampler"](f, PROBE, rng)  # may return fewer than PROBE rows
        if valid(rows, [f] * len(rows)).any():
            faces.append(f)
    return faces


def run_seed(job):
    seed, faces, n_iter, out = job
    path = out / f"seed_{seed:02d}.json"
    if path.exists():
        return json.loads(path.read_text())
    w = world()
    rec = {"seed": seed, "k_bircher": len(faces)}

    stamps, cost_times = [], []

    def cost_fn(vps):
        stamps.append(time.perf_counter())
        D = distance_matrix(vps[:, :3], w["grid"], method="astar")
        check_D(D)
        cost_times.append(time.perf_counter() - stamps[-1])
        return D

    t0 = time.perf_counter()
    vps, tour, hist = bircher_plan(faces, sample_fn, cost_fn, n_iter=n_iter, n_samples=N_SAMPLES,
                                   seed=seed, tsp_method="lkh")  # LKH SEED = seed + 1
    stamps.append(time.perf_counter())
    rec.update(bircher_length=min(hist), bircher_history=hist, bircher_iters=len(hist),
               bircher_time=stamps[-1] - t0, bircher_cost_fn_time=sum(cost_times),
               bircher_iter_times=list(np.diff(stamps)),
               bircher_valid_final=int(valid(vps, faces).sum()))

    t0 = time.perf_counter()
    m = w["mesh"]
    cands = generate_candidates(m, N_CANDIDATES, seed, z_min=w["ground"])
    cands = cands[valid_pose(cands)]
    vis = visibility_matrix(m, cands)[faces, :]
    areas = np.asarray(m.areas)[faces]
    chosen = set_cover(vis, areas, 1.0, "greedy")
    seen = np.asarray(vis[:, chosen].sum(axis=1)).ravel() > 0
    D = distance_matrix(cands[chosen, :3], w["grid"], method="astar")
    check_D(D)
    rec.update(two_phase_k=len(chosen), two_phase_candidates=len(cands),
               two_phase_coverage=float(areas[seen].sum() / areas.sum()),
               bircher_area=float(areas.sum()), two_phase_setup_time=time.perf_counter() - t0)
    for meth in TOUR_METHODS:
        t1 = time.perf_counter()
        t = solve_tour(D, meth, **({"seed": seed + 1} if meth == "lkh" else {}))
        rec[f"two_phase_{meth}"] = tour_length(D, t)
        rec[f"two_phase_{meth}_time"] = time.perf_counter() - t1
    path.write_text(json.dumps(rec))
    print(f"  seed {seed}: bircher {rec['bircher_length']:.1f} m ({len(hist)} iters, "
          f"{rec['bircher_time'] / 60:.1f} min)  two-phase k={len(chosen)} lkh {rec['two_phase_lkh']:.1f} m",
          flush=True)
    return rec


def valid_pose(cands):
    """Two-phase candidates: above the ground slab and in a free voxel (no face to see yet)."""
    w = world()
    g = w["grid"]
    idx = g.world_to_index(cands[:, :3])
    inside = np.all((idx >= 0) & (idx < g.shape), axis=1)
    return (cands[:, 2] > w["ground"]) & ~(inside & g.blocked[tuple(np.clip(idx, 0, np.array(g.shape) - 1).T)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--n-iter", type=int, default=8)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--out", type=Path, default=Path("results/tv3/bigben"))
    a = ap.parse_args()
    if not os.environ.get("LKH_BIN"):
        raise SystemExit("LKH_BIN is not set")
    a.out.mkdir(parents=True, exist_ok=True)
    print(environment(), flush=True)
    w = world()
    faces = coverable_faces()
    print(f"BigBen: {len(w['mesh'].faces)} triangles, {len(faces)} coverable (dropped "
          f"{len(w['mesh'].faces) - len(faces)}); res {RES} m, clearance >= {INFLATE} m (conservative, "
          f"blocked within {INFLATE + np.sqrt(3) * RES:.2f} m of solid cell centres), "
          f"ground slab z <= {w['ground']:.2f}, {w['n_filled']} interior cells filled; "
          f"seeds 0..{a.seeds - 1}, n_iter {a.n_iter}, {N_SAMPLES} samples, LKH SEED = seed + 1", flush=True)

    jobs = [(s, faces, a.n_iter, a.out) for s in range(a.seeds)]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        recs = list(pool.map(run_seed, jobs))

    flat = [{k: v for k, v in r.items() if not isinstance(v, list)} for r in recs]
    write_csv(flat, a.out / "bigben.csv")
    cols = ["bircher_length", "two_phase_lkh", "two_phase_2opt", "two_phase_nn", "two_phase_christofides",
            "two_phase_doubletree", "two_phase_k", "two_phase_coverage", "bircher_iters", "bircher_time"]
    summarize(flat, [], cols, a.out / "bigben_summary.csv")
    from scipy.stats import wilcoxon
    med = lambda key: np.median([r[key] for r in recs])
    print("\n== not the same problem: different k, coverage and budget (median over seeds) ==")
    print(f"  bircher:   k {med('k_bircher'):.0f}, coverage 1 of the coverable area, "
          f"{med('bircher_iters'):.0f} cost_fn calls (one {med('k_bircher'):.0f} x {med('k_bircher'):.0f} D each), "
          f"time {med('bircher_time') / 60:.1f} min")
    print(f"  two-phase: k {med('two_phase_k'):.1f}, coverage {med('two_phase_coverage'):.4f}, 1 D, "
          f"time {np.median([r['two_phase_setup_time'] + r['two_phase_lkh_time'] for r in recs]) / 60:.1f} min "
          f"(candidates, Vis, set cover, D, LKH)")
    b = np.array([r["bircher_length"] for r in recs])
    tests = [(meth, np.array([r[f"two_phase_{meth}"] for r in recs])) for meth in ("lkh", "2opt")]
    p = [wilcoxon(b, x).pvalue for _, x in tests]
    print("\n== tour length (m): paired two-sided Wilcoxon over seeds, Holm over the 2 tests ==")
    for (meth, x), pv, ph in zip(tests, p, holm(p)):
        print(f"  bircher vs two-phase {meth}: median {np.median(b):.1f} vs {np.median(x):.1f}, "
              f"bircher shorter on {(b < x).sum()}/{len(b)}, p = {pv:.2g}, p_holm = {ph:.2g}")
    gaps = {m: [r[f"two_phase_{m}"] / r["two_phase_lkh"] - 1 for r in recs] for m in TOUR_METHODS}
    print("\n== phase-2 gap on the two-phase D of BigBen, to LKH: median [Q1, Q3] % ==")
    for m, g in gaps.items():
        q1, med, q3 = np.percentile(100 * np.array(g), [25, 50, 75])
        print(f"  {m:12s} {med:6.2f} [{q1:.2f}, {q3:.2f}]")


if __name__ == "__main__":
    main()
