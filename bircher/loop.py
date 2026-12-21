from __future__ import annotations

from typing import Callable

import numpy as np

from tsp import solve_tour, tour_length

# Functions passed in
#   sample_fn(f, n, rng) -> (n, 5) array [x, y, z, yaw, pitch]; EVERY row sees triangle f
#   cost_fn(vps)         -> (k, k) cost matrix (metric-closed)
#   local_cost(p, q)     -> cheap cost estimate between two viewpoints, used when resampling
SampleFn = Callable[[int, int, np.random.Generator], np.ndarray]
CostFn = Callable[[np.ndarray], np.ndarray]


def euclid(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    return np.linalg.norm(p[..., :3] - q[..., :3], axis=-1)


def bircher_plan(
    faces: list[int],
    sample_fn: SampleFn,
    cost_fn: CostFn,
    n_iter: int = 20,
    n_samples: int = 30,
    tol: float = 1e-3,
    tsp_method: str = "lkh",
    local_cost: Callable = euclid,
    seed: int = 0,
    counters: dict | None = None,
    **tsp_kw,
):
    """Return (viewpoints (k, 5), tour list[int], history list[float] of tour length per round)."""
    rng = np.random.default_rng(seed)
    if tsp_method == "lkh":
        tsp_kw.setdefault("seed", seed + 1)  # LKH is randomised too: tie its SEED to the run's seed
    k = len(faces)

    # Start: any valid viewpoint for each triangle
    vps = np.stack([sample_fn(f, 1, rng)[0] for f in faces])

    history: list[float] = []
    best = (np.inf, None, None)
    for it in range(n_iter):
        D = cost_fn(vps)
        tour = solve_tour(D, tsp_method, start=0, **tsp_kw)
        L = tour_length(D, tour)
        history.append(L)
        if L < best[0]:
            best = (L, vps.copy(), tour)
        # stop on a small improvement; a longer tour (the resampling uses local_cost, not D)
        # does not stop the loop, and the best round is returned anyway
        if it > 0 and 0 <= history[-2] - L < tol * history[-2]:
            break
        if it == n_iter - 1:
            break  # a resampling here would never be evaluated

        # Resample in tour order, using the already updated viewpoint of the previous stop
        for idx in range(k):
            i = tour[idx]
            prev_vp = vps[tour[idx - 1]]
            next_vp = vps[tour[(idx + 1) % k]]
            cand = np.vstack([vps[i][None], sample_fn(faces[i], n_samples, rng)])
            score = local_cost(cand, prev_vp) + local_cost(cand, next_vp)
            vps[i] = cand[int(np.argmin(score))]  # kept when no candidate is better

    if counters is not None:
        counters["bircher_iters"] = len(history)
        counters["bircher_history"] = history
    L, vps_best, tour_best = best
    return vps_best, tour_best, history
