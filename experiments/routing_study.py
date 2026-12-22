"""Study of the routing module on synthetic geometry: scaling in k, profiling, design ablations.

    python -m experiments.routing_study --out results/routing_study

The scene is an L-shaped block of 20 x 20 x 10 m with random viewpoints around it. It needs
no other module, so the numbers describe `routing/` alone and are not pipeline results.
"""
from __future__ import annotations

import argparse
import cProfile
import csv
import pstats
import time
from pathlib import Path

import numpy as np
import trimesh

from routing import build_voxels, distance_matrix

from .scaling import fit_loglog
from .stats import pairwise_wilcoxon, summarize

INFLATE = 0.5
CONFIGS = [(m, s) for s in (True, False) for m in ("astar", "dijkstra")]
PROFILE_GROUPS = {
    "A* search": {"astar", "h", "heappush", "heappop", "reconstruct", "get", "add", "divmod", "abs"},
    "line of sight": {"line_of_sight", "setup", "floor", "min", "_count"},
    "string pulling": {"string_pull", "_polyline_length", "route_length", "centre", "unflat"},
    "metric closure": {"metric_closure"},
}


def scene() -> trimesh.Trimesh:
    """L-shaped block: a 20 x 10 x 10 m wing and a 10 x 10 x 10 m wing sharing a corner."""
    wing_x = trimesh.creation.box(extents=(20.0, 10.0, 10.0))
    wing_x.apply_translation((10.0, 5.0, 5.0))
    wing_y = trimesh.creation.box(extents=(10.0, 10.0, 10.0))
    wing_y.apply_translation((5.0, 15.0, 5.0))
    return trimesh.util.concatenate([wing_x, wing_y])


def viewpoints(mesh, k: int, seed: int, clearance: float = 2.0, spread: float = 6.0,
               floor: float | None = None) -> np.ndarray:
    """k random points at least ``clearance`` outside the bounding box of the mesh."""
    rng = np.random.default_rng(seed)
    lo, hi = mesh.bounds
    out = []
    while len(out) < k:
        p = rng.uniform(lo - spread, hi + spread)
        if (floor is None or p[2] >= floor) and (np.any(p < lo - clearance) or np.any(p > hi + clearance)):
            out.append(p)
    return np.array(out)


def measure(job: tuple) -> dict:
    """One distance matrix: (k, seed, res, method, smooth) -> metrics and counters."""
    k, seed, res, method, smooth = job
    mesh = scene()
    grid = build_voxels(mesh, res, INFLATE)
    pts = viewpoints(mesh, k, seed, floor=grid.floor)
    grid = grid.expanded_to(pts)
    counters: dict = {}
    start = time.perf_counter()
    D = distance_matrix(pts, grid, method=method, smooth=smooth, counters=counters)
    elapsed = time.perf_counter() - start
    upper = np.triu_indices(k, 1)
    euclid = np.linalg.norm(pts[:, None] - pts[None], axis=2)[upper]
    return {
        "k": k, "seed": seed, "res": res, "method": method, "smooth": smooth,
        "n_free": int(grid.blocked.size - grid.blocked.sum()),
        "time_s": elapsed,
        "mean_distance": float(D[upper].mean()),
        "detour_ratio": float((D[upper] / euclid).mean()),
        **{c: counters[c] for c in ("nodes_expanded", "heap_pops", "los_checks", "los_pairs",
                                    "searched_pairs", "closure_updates", "closure_max_reduction")},
    }


def profile(k: int = 60, seed: int = 0, res: float = 0.5) -> list[dict]:
    """Share of the run time per part of `distance_matrix` (A*, smoothing on), from cProfile."""
    mesh = scene()
    pts = viewpoints(mesh, k, seed)
    grid = build_voxels(mesh, res, INFLATE).expanded_to(pts)
    grid.flat  # build the flat grid outside the profile
    profiler = cProfile.Profile()
    profiler.enable()
    distance_matrix(pts, grid, method="astar", smooth=True)
    profiler.disable()
    stats = pstats.Stats(profiler).stats  # (file, line, name) -> (cc, nc, tottime, cumtime, callers)
    total = sum(v[2] for v in stats.values())
    shares = {group: 0.0 for group in PROFILE_GROUPS}
    shares["other"] = 0.0
    for (_, _, name), value in stats.items():
        short = name.split(" ")[-1].strip("<>").split(".")[-1].rstrip("}").strip("'")
        group = next((g for g, names in PROFILE_GROUPS.items() if short in names), "other")
        shares[group] += value[2]
    return [{"part": g, "seconds": s, "share": s / total} for g, s in shares.items()]


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def med_iqr(values) -> str:
    s = summarize(values)
    return f"{s['median']:.4g} [{s['q1']:.4g}, {s['q3']:.4g}]"


def cube_errors():
    """Compare a symmetric cube crossing against the continuous edge detour."""
    cube = trimesh.creation.box(extents=(2., 2., 2.))
    points = np.array([[-3., 0., 0.], [3., 0., 0.]])
    optimum = 2 + 2 * np.sqrt(5)
    rows = []
    for res in (0.5, 0.25, 0.125):
        grid = build_voxels(cube, res, 0.)
        for smooth in (False, True):
            length = distance_matrix(points, grid, smooth=smooth)[0, 1]
            rows.append(dict(res=res, smooth=smooth, length=length,
                             error_pct=100 * (length / optimum - 1)))
    return rows


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="results/routing_study")
    parser.add_argument("--seeds", type=int, default=30)
    args = parser.parse_args(argv)
    out = Path(args.out)

    write_csv(out / "cube_errors.csv", cube_errors())
    scaling_jobs = [(k, seed, 0.5, m, True) for k in (10, 20, 40, 80) for seed in range(3) for m in ("astar", "dijkstra")]
    ablation_jobs = [(30, seed, 0.5, m, s) for seed in range(args.seeds) for m, s in CONFIGS]
    res_jobs = [(30, seed, res, "astar", True) for seed in range(10) for res in (1.0, 0.5, 0.25)]
    # Run timing measurements sequentially to avoid contention between jobs.
    scaling = list(map(measure, scaling_jobs))
    ablation = list(map(measure, ablation_jobs))
    resolution = list(map(measure, res_jobs))
    write_csv(out / "scaling_k.csv", scaling)
    write_csv(out / "ablation.csv", ablation)
    write_csv(out / "resolution.csv", resolution)

    print("== scaling in k (res 0.5, smoothing on, median of 3 seeds)")
    for method in ("astar", "dijkstra"):
        ks, times = [], []
        for k in (10, 20, 40, 80):
            rows = [r for r in scaling if r["k"] == k and r["method"] == method]
            ks.append(k)
            times.append(float(np.median([r["time_s"] for r in rows])))
            print(f"{method:9s} k={k:3d} time={times[-1]:7.2f}s searched={np.median([r['searched_pairs'] for r in rows]):6.0f} "
                  f"nodes={np.median([r['nodes_expanded'] for r in rows]):10.0f} los={np.median([r['los_checks'] for r in rows]):8.0f}")
        print(f"{method:9s} slope of time against k: {fit_loglog(ks, times)['slope']:.2f}")

    print(f"== ablation (k=30, res 0.5, {args.seeds} seeds): median [q1, q3]")
    by_config = {f"{m}/{'smooth' if s else 'exact'}": [r for r in ablation if r["method"] == m and r["smooth"] == s]
                 for m, s in CONFIGS}
    for name, rows in by_config.items():
        rows.sort(key=lambda r: r["seed"])
        print(f"{name:16s} time={med_iqr([r['time_s'] for r in rows])} mean_dist={med_iqr([r['mean_distance'] for r in rows])} "
              f"detour={med_iqr([r['detour_ratio'] for r in rows])} nodes={med_iqr([r['nodes_expanded'] for r in rows])} "
              f"closure_updates={med_iqr([r['closure_updates'] for r in rows])} searched={med_iqr([r['searched_pairs'] for r in rows])}")
    tests = []
    for metric in ("mean_distance", "time_s"):
        for test in pairwise_wilcoxon({name: {r["seed"]: r[metric] for r in rows} for name, rows in by_config.items()}):
            tests.append({"metric": metric, **test})
            print(f"{metric:14s} {test['a']:16s} vs {test['b']:16s} median_diff={test['median_diff']:9.4g} "
                  f"p={test['p']:.2e} p_holm={test['p_holm']:.2e} significant={test['significant']}")
    write_csv(out / "ablation_tests.csv", tests)

    print("== resolution (k=30, A*, smoothing on, 10 seeds): median [q1, q3]")
    finest = {r["seed"]: r["mean_distance"] for r in resolution if r["res"] == 0.25}
    for res in (1.0, 0.5, 0.25):
        rows = [r for r in resolution if r["res"] == res]
        error = [100 * (r["mean_distance"] / finest[r["seed"]] - 1) for r in rows]
        print(f"res={res:4.2f} n_free={rows[0]['n_free']:8d} time={med_iqr([r['time_s'] for r in rows])} "
              f"mean_dist={med_iqr([r['mean_distance'] for r in rows])} diff_vs_0.25_pct={med_iqr(error)} "
              f"snapped/searched={med_iqr([r['searched_pairs'] for r in rows])}")

    print("== profile (k=60, res 0.5, A*, smoothing on)")
    shares = profile()
    write_csv(out / "profile.csv", shares)
    for row in shares:
        print(f"{row['part']:16s} {row['seconds']:7.2f}s {100 * row['share']:5.1f}%")


if __name__ == "__main__":
    main()
