"""Wiring check: the Bircher loop with cost_fn = routing.distance_matrix (TV4).

    python -m bircher.routing_check [--seeds 5] [--n-iter 10] [--out results/tv3]

Mesh: TV4's L-shaped block (experiments/routing_study.py, 24 triangles), voxels and UAV
radius as in that study. sample_fn is a STAND-IN until geometry/ (TV1) has visibility: a
point on face f, moved along the face normal (tilted up to MAX_TILT) by D_MIN..D_MAX metres,
kept only if its voxel is free; there is no occlusion test. Faces with no free sample after
PROBE tries in less than MIN_ACCEPT of them (faces hidden where the two wings touch) are dropped.
This checks that the modules fit together; the numbers are not results.
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np

from bircher import bircher_plan
from experiments.routing_study import INFLATE, scene
from routing import build_voxels, distance_matrix
from tsp.routing_study import RES, check_D
from tsp.study import write_csv

D_MIN, D_MAX = 1.5, 3.0         # distance from the surface (m)
MAX_TILT = np.radians(30)       # largest angle between the view ray and the face normal
PROBE = 200                     # tries to estimate how often a face gets a free sample
MIN_ACCEPT = 0.05               # faces below this share of free samples are dropped


class StandInSampler:
    def __init__(self, mesh, grid):
        self.tri = mesh.vertices[mesh.faces]          # (m, 3, 3)
        self.normal = mesh.face_normals
        self.grid = grid

    def free(self, p):
        i = self.grid.world_to_index(p[None])[0]
        b = self.grid.blocked
        inside = np.all(i >= 0) and np.all(i < b.shape)
        return not (inside and b[tuple(i)])

    def draw(self, f, rng):
        """One candidate viewpoint of face f, or None if its voxel is blocked."""
        n = self.normal[f]
        target = rng.dirichlet(np.ones(3)) @ self.tri[f]
        d = n + np.tan(MAX_TILT) * rng.uniform() * _unit_perp(n, rng)
        d /= np.linalg.norm(d)
        p = target + rng.uniform(D_MIN, D_MAX) * d
        if not self.free(p):
            return None
        look = target - p
        return np.array([*p, np.arctan2(look[1], look[0]), np.arctan2(look[2], np.hypot(look[0], look[1]))])

    def acceptance(self, f, rng):
        return np.mean([self.draw(f, rng) is not None for _ in range(PROBE)])

    def one(self, f, rng):
        """One free viewpoint of face f; kept faces accept >= MIN_ACCEPT, so 20 / MIN_ACCEPT tries suffice."""
        for _ in range(int(20 / MIN_ACCEPT)):
            v = self.draw(f, rng)
            if v is not None:
                return v
        return None

    def __call__(self, f, n, rng):
        out = [self.one(f, rng) for _ in range(n)]
        if any(o is None for o in out):
            raise RuntimeError(f"face {f}: no free sample")
        return np.stack(out)


def _unit_perp(n, rng):
    v = rng.normal(size=3)
    v -= (v @ n) * n
    return v / np.linalg.norm(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--n-iter", type=int, default=10)
    ap.add_argument("--n-samples", type=int, default=30)
    ap.add_argument("--out", type=Path, default=Path("results/tv3"))
    a = ap.parse_args()

    mesh = scene()
    lo, hi = mesh.bounds
    pad = D_MAX + 1.0
    corners = np.array([[x, y, z] for x in (lo[0] - pad, hi[0] + pad)
                        for y in (lo[1] - pad, hi[1] + pad) for z in (lo[2] - pad, hi[2] + pad)])
    grid = build_voxels(mesh, RES, INFLATE).expanded_to(corners)
    sampler = StandInSampler(mesh, grid)
    probe_rng = np.random.default_rng(12345)
    faces = [f for f in range(len(mesh.faces)) if sampler.acceptance(f, probe_rng) >= MIN_ACCEPT]
    print(f"mesh: TV4 L-block, {len(mesh.faces)} triangles, {len(faces)} viewable "
          f"(dropped {len(mesh.faces) - len(faces)}); res {RES} m, inflate {INFLATE} m; "
          f"stand-in sample_fn {D_MIN}-{D_MAX} m along the normal, tilt <= 30 deg; tsp = lkh")

    rows = []
    for seed in range(a.seeds):
        stamps, cost_times = [], []

        def cost_fn(vps):
            stamps.append(time.perf_counter())
            D = distance_matrix(vps[:, :3], grid, method="astar", smooth=True)
            cost_times.append(time.perf_counter() - stamps[-1])
            check_D(D)
            return D

        c: dict = {}
        _, tour, hist = bircher_plan(faces, sampler, cost_fn, n_iter=a.n_iter, n_samples=a.n_samples,
                                     seed=seed, counters=c)
        stamps.append(time.perf_counter())
        assert sorted(tour) == list(range(len(faces)))
        for it, L in enumerate(hist):
            rows.append(dict(seed=seed, iter=it + 1, length=L, iter_time=stamps[it + 1] - stamps[it],
                             cost_fn_time=cost_times[it]))
        print(f"  seed {seed}: " + " -> ".join(f"{L:.1f}" for L in hist)
              + f" m  ({len(hist)} iters, best {min(hist):.1f} m, "
              f"{100 * (1 - min(hist) / hist[0]):.1f}% shorter; "
              f"median {np.median([r['iter_time'] for r in rows if r['seed'] == seed]):.1f} s/iter, "
              f"of which cost_fn {np.median(cost_times):.1f} s)", flush=True)
    write_csv(rows, a.out / "bircher_routing.csv")


if __name__ == "__main__":
    main()
