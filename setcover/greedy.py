"""Greedy algorithms for (partial) set cover on the visibility matrix.

All three variants return exactly the same sequence of viewpoints: at every
step they select argmax_v gain(v), ties broken by the smallest index. They
differ only in how gains are maintained, which is the design choice studied
in the ablation:

    naive        recompute every gain each iteration      O(k * nnz)
    incremental  subtract a_f from gain[u] for u in col(f)  O(nnz + k * m)
    lazy         max-heap of stale gains (submodularity)  O(nnz + m + P log m + E)  (P pops, E entries rescanned)

Gains are kept in integer units (areas quantised to int64) so that every
variant does exact arithmetic and ties are broken identically. For partial
area cover, stopping uses the original areas, not the quantised target.
This adds O(k * n) worst-case mask checks to the gain-maintenance costs.
"""
from __future__ import annotations

import heapq
import time
from dataclasses import dataclass, field

import numpy as np

from .instance import SetCoverInstance

_SCALE_TOTAL = 2 ** 40  # total quantised weight of the coverable area


@dataclass
class GreedyResult:
    selected: list[int]
    covered_fraction: float            # of the coverable area (real areas)
    runtime_s: float
    method: str
    counters: dict = field(default_factory=dict)

    @property
    def k(self) -> int:
        return len(self.selected)


def integer_weights(inst: SetCoverInstance, weights: str = "area") -> np.ndarray:
    """Quantised weights w_f >= 1 for coverable triangles, 0 for the rest."""
    cov = inst.coverable()
    w = np.zeros(inst.n, dtype=np.int64)
    if weights == "count":
        w[cov] = 1
    elif weights == "area":
        a = inst.area[cov]
        w[cov] = np.maximum(1, np.rint(a / a.sum() * _SCALE_TOTAL)).astype(np.int64)
    else:
        raise ValueError("weights must be 'area' or 'count'")
    return w


def integer_target(w: np.ndarray, tau: float) -> int:
    total = int(w.sum())
    if tau >= 1.0:
        return total
    return int(np.ceil(tau * total - 1e-9))


def _finish(inst, selected, t0, method, counters) -> GreedyResult:
    runtime = time.perf_counter() - t0
    frac = inst.covered_area(selected) / inst.coverable_area()
    return GreedyResult(selected, frac, runtime, method, counters)


def greedy_naive(inst: SetCoverInstance, tau: float = 1.0, weights: str = "area") -> GreedyResult:
    t0 = time.perf_counter()
    w = integer_weights(inst, weights)
    area_target = inst.target(tau)
    target = integer_target(w, tau)
    rem = w.copy()                    # weight still uncovered (0 once covered)
    covered = 0
    selected: list[int] = []
    evals = 0
    work = 0
    while (float(inst.area[(rem == 0) & (w > 0)].sum()) < area_target
           if weights == "area" and tau < 1.0 else covered < target):
        gains = np.asarray(inst.vis.astype(np.int64) @ rem).ravel()
        evals += inst.m
        work += inst.nnz
        v = int(np.argmax(gains))     # argmax returns the smallest index on ties
        if gains[v] <= 0:
            raise RuntimeError("infeasible: target exceeds coverable weight")
        selected.append(v)
        covered += int(gains[v])
        rem[inst.row(v)] = 0
    return _finish(inst, selected, t0, "naive",
                   {"gain_evals": evals, "entries_touched": work, "iterations": len(selected)})


def greedy_incremental(inst: SetCoverInstance, tau: float = 1.0, weights: str = "area") -> GreedyResult:
    t0 = time.perf_counter()
    w = integer_weights(inst, weights)
    area_target = inst.target(tau)
    target = integer_target(w, tau)
    gains = np.asarray(inst.vis.astype(np.int64) @ w).ravel()
    is_cov = w == 0                   # non-coverable triangles count as done
    covered = 0
    selected: list[int] = []
    updates = inst.nnz                # initial gains
    indptr, indices = inst.vis_csc.indptr, inst.vis_csc.indices
    while (float(inst.area[is_cov & (w > 0)].sum()) < area_target
           if weights == "area" and tau < 1.0 else covered < target):
        v = int(np.argmax(gains))
        if gains[v] <= 0:
            raise RuntimeError("infeasible: target exceeds coverable weight")
        selected.append(v)
        covered += int(gains[v])
        row = inst.row(v)
        new = row[~is_cov[row]]
        is_cov[new] = True
        for f in new:                 # gain[u] -= w_f for every u that sees f
            us = indices[indptr[f]:indptr[f + 1]]
            gains[us] -= w[f]
            updates += len(us)
    return _finish(inst, selected, t0, "incremental",
                   {"gain_updates": updates, "argmax_scans": len(selected), "iterations": len(selected)})


def greedy_lazy(inst: SetCoverInstance, tau: float = 1.0, weights: str = "area") -> GreedyResult:
    """Lazy greedy (Minoux 1978).

    Invariant: for every heap entry (-g, v), g >= current gain(v), because
    coverage is submodular and gains never increase. Hence if the freshly
    recomputed key of the popped viewpoint is <= the smallest key left in the
    heap (lexicographically on (-gain, index)), it is the true argmax.
    """
    t0 = time.perf_counter()
    w = integer_weights(inst, weights)
    area_target = inst.target(tau)
    target = integer_target(w, tau)
    rem = w.copy()
    indptr, indices = inst.vis.indptr, inst.vis.indices
    init = np.asarray(inst.vis.astype(np.int64) @ w).ravel()
    heap = [(-int(g), v) for v, g in enumerate(init) if g > 0]
    heapq.heapify(heap)
    covered = 0
    selected: list[int] = []
    pops = recomputes = pushes = entries = 0
    done = False
    while not done:
        if not heap:
            raise RuntimeError("infeasible: target exceeds coverable weight")
        _, v = heapq.heappop(heap)
        pops += 1
        row = indices[indptr[v]:indptr[v + 1]]
        g = int(rem[row].sum())
        recomputes += 1
        entries += len(row)
        if g <= 0:
            continue                  # never useful again: drop it
        if not heap or (-g, v) <= heap[0]:
            selected.append(v)
            covered += g
            rem[row] = 0
            done = (float(inst.area[(rem == 0) & (w > 0)].sum()) >= area_target
                    if weights == "area" and tau < 1.0 else covered >= target)
        else:
            heapq.heappush(heap, (-g, v))
            pushes += 1
    return _finish(inst, selected, t0, "lazy",
                   {"heap_pops": pops, "gain_evals": recomputes, "heap_pushes": pushes,
                    "entries_touched": entries + inst.nnz, "iterations": len(selected)})


def prune_redundant(inst: SetCoverInstance, selected, tau: float = 1.0, weights: str = "area"):
    """Reverse delete: drop viewpoints (latest first) while the cover stays feasible.

    Returns (kept, removed_count). Never increases |S| and keeps feasibility.
    """
    w = integer_weights(inst, weights)
    area_target = inst.target(tau)
    target = integer_target(w, tau)
    cnt = np.zeros(inst.n, dtype=np.int64)
    for v in selected:
        cnt[inst.row(v)] += 1
    covered = int(w[cnt > 0].sum())
    kept = list(selected)
    for v in reversed(list(selected)):
        row = inst.row(v)
        lost = int(w[row][cnt[row] == 1].sum())
        cnt[row] -= 1
        if (float(inst.area[cnt > 0].sum()) >= area_target
                if weights == "area" and tau < 1.0 else covered - lost >= target):
            covered -= lost
            kept.remove(v)
        else:
            cnt[row] += 1
    return kept, len(selected) - len(kept)


GREEDY_VARIANTS = {"naive": greedy_naive, "incremental": greedy_incremental, "lazy": greedy_lazy}
