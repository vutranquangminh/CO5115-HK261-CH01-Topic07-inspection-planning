"""MAX-MIN Ant System that builds the viewpoint set and the tour at the same time.

Each ant walks from viewpoint to viewpoint and stops once the coverage target is met, so the
visited nodes are the chosen set and the walk is the tour. Pheromone lives on edges (|V| x |V|).
Reference: Stuetzle & Hoos 2000, MAX-MIN Ant System.
"""

from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp

from .tour import _add, tour_length, two_opt


def aco_joint(
    Vis,
    areas: np.ndarray,
    tau: float,
    D: np.ndarray,
    n_ants: int = 20,
    n_iter: int = 50,
    alpha: float = 1.0,
    beta: float = 2.0,
    rho: float = 0.1,
    local_search: bool = True,
    start: int | None = None,
    seed: int = 0,
    time_limit: float | None = None,
    counters: dict | None = None,
) -> list[int]:
    """MAX-MIN Ant System for the joint problem; returns the global-best plan.

    An ant moves with p ~ ph[cur]^alpha * eta^beta, eta = gain / (1 + D[cur] / dbar), over
    unvisited candidates with positive gain. Local search prunes redundant viewpoints (reverse
    order, never `start`) and then runs 2-opt. After each iteration pheromone evaporates, the
    iteration-best plan (every 5th iteration the global-best) deposits 1/L, and values are clipped
    to [tau_min, tau_max]. `time_limit` (seconds) stops after the iteration that exceeded it.
    Raises ValueError when the coverage target cannot be reached. Deterministic for a given seed.

    Time per ant O(nnz touched + |S_ant| * |V|) construction + O(passes * k^2) 2-opt
    + O(|V|^2) per iteration for evaporation and clipping, O(|F| + |V|) allocation per ant; memory
    O(|V|^2) for the pheromone matrix (same order as D). Guarantee: none in finite time; with
    tau_min > 0 every plan keeps a positive probability, so the probability of having sampled an
    optimal plan tends to 1 as iterations grow (Stuetzle & Dorigo 2002).
    Counters: ants, iterations, steps, pruned, two_opt_moves, two_opt_evals.
    """
    if not 0 < tau <= 1:
        raise ValueError("tau must be in (0, 1]")
    rng = np.random.default_rng(seed)
    Vis = sp.csr_matrix(Vis)
    Vc = sp.csc_matrix(Vis, copy=True)
    Vc.eliminate_zeros()
    n_f, n = Vis.shape
    total = float(areas.sum())
    target = tau * total - 1e-9 * total
    eps = 1e-12 * total
    off = n * (n - 1)
    dbar = (D.sum() - np.trace(D)) / off if off else 0.0
    if dbar <= 0:
        dbar = 1.0
    gain0 = np.asarray(Vis.T @ areas, dtype=float).ravel()
    stats = {"ants": 0, "iterations": 0, "steps": 0, "pruned": 0}
    ls_counters: dict = {}

    def faces_of(v: int) -> np.ndarray:
        return Vc.indices[Vc.indptr[v] : Vc.indptr[v + 1]]

    def construct(ph: np.ndarray) -> list[int]:
        gain = gain0.copy()
        covered = np.zeros(n_f, dtype=bool)
        visited = np.zeros(n, dtype=bool)
        plan: list[int] = []
        area = 0.0

        def move(v: int) -> float:
            faces = faces_of(v)
            new = faces[~covered[faces]]
            covered[new] = True
            gain[:] -= np.asarray(Vis[new].T @ areas[new]).ravel()
            visited[v] = True
            plan.append(v)
            return float(areas[new].sum())

        cur = start
        if start is not None:
            area += move(int(start))
        while area < target:
            feas = (~visited) & (gain > eps)
            if not feas.any():
                raise ValueError("coverage target unreachable: no candidate adds uncovered area")
            if cur is None:
                w = np.where(feas, gain, 0.0) ** beta
            else:
                eta = gain / (1 + D[cur] / dbar)
                w = np.where(feas, ph[cur] ** alpha * eta**beta, 0.0)
            cur = int(rng.choice(n, p=w / w.sum()))
            area += move(cur)
            stats["steps"] += 1
        return plan

    def prune(plan: list[int]) -> list[int]:
        cnt = np.zeros(n_f, dtype=np.int64)
        for v in plan:
            cnt[faces_of(v)] += 1
        area = float(areas[cnt > 0].sum())
        keep = list(plan)
        for v in reversed(plan):
            if v == start:
                continue
            faces = faces_of(v)
            lost = float(areas[faces[cnt[faces] == 1]].sum())
            if area - lost >= target:
                area -= lost
                cnt[faces] -= 1
                keep.remove(v)
                stats["pruned"] += 1
        return keep

    ph = np.ones((n, n))
    best_plan: list[int] = []
    best_len = np.inf
    t0 = time.perf_counter()
    for it in range(n_iter):
        it_plan: list[int] = []
        it_len = np.inf
        for _ in range(n_ants):
            plan = construct(ph)
            if local_search:
                plan = two_opt(D, prune(plan), ls_counters)
            length = tour_length(D, plan)
            stats["ants"] += 1
            if length < it_len:
                it_plan, it_len = plan, length
        stats["iterations"] += 1
        if it_len < best_len:
            best_plan, best_len = it_plan, it_len
        if best_len == 0:
            break
        src = best_plan if (it + 1) % 5 == 0 else it_plan
        src_len = best_len if (it + 1) % 5 == 0 else it_len
        ph *= 1 - rho
        a = np.array(src)
        b = np.roll(a, -1)
        ph[a, b] += 1 / src_len
        ph[b, a] += 1 / src_len
        tau_max = 1 / (rho * best_len)
        # ponytail: simplified MMAS lower bound, the paper's p_best formula if convergence is too fast
        tau_min = tau_max / (2 * n)
        if it == 0:
            ph[:] = tau_max
        np.clip(ph, tau_min, tau_max, out=ph)
        if time_limit is not None and time.perf_counter() - t0 > time_limit:
            break

    for key, val in stats.items():
        _add(counters, key, val)
    for key, val in ls_counters.items():
        _add(counters, key, val)
    return [int(v) for v in best_plan]
