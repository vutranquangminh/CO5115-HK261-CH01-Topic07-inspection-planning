"""Tour and coverage helpers shared by the joint-planning methods.

A plan is a list of candidate indices in visiting order; the tour is closed, so its length
includes the leg from the last viewpoint back to the first.
"""

from __future__ import annotations

import numpy as np


def _add(counters: dict | None, key: str, n: int) -> None:
    if counters is not None:
        counters[key] = counters.get(key, 0) + int(n)


def tour_length(D: np.ndarray, order) -> float:
    """Length of the closed tour `order` under D.

    Time O(k), memory O(k) for k = len(order); uses fancy indexing on the dense matrix D.
    """
    if len(order) <= 1:
        return 0.0
    t = np.asarray(order)
    return float(D[t, np.roll(t, -1)].sum())


def coverage(Vis, areas: np.ndarray, order) -> float:
    """Covered area fraction in [0, 1] of the plan `order` (0.0 when total area is 0).

    Time O(nnz(Vis)) per call (tocsc converts the whole matrix), memory O(|F|).
    """
    total = float(areas.sum())
    if total <= 0 or len(order) == 0:
        return 0.0
    seen = np.asarray(Vis.tocsc()[:, list(order)].sum(axis=1)).ravel() > 0
    return float(areas[seen].sum() / total)


def two_opt(D: np.ndarray, order, counters: dict | None = None, max_passes: int = 1000) -> list[int]:
    """2-opt local search on the closed tour `order` (first-improvement per i, best j).

    A pass loops over i and evaluates, vectorised over j, the delta of replacing edges
    (t[i], t[i+1]) and (t[j], t[j+1]) by (t[i], t[j]) and (t[i+1], t[j+1]); the best delta is
    applied when it is below -1e-12 (reverse t[i+1..j]). Passes repeat until one makes no move.
    t[0] never moves. Returns a new list. Counters: two_opt_moves, two_opt_evals.

    Time O(k^2) per pass, memory O(k); uses a numpy array of the tour and dense D.
    """
    t = np.array(order, dtype=np.int64)
    k = len(t)
    if k <= 3:
        return list(order)
    moves = evals = 0
    for _ in range(max_passes):
        moved = False
        for i in range(k - 1):
            js = np.arange(i + 2, k - 1 if i == 0 else k)
            if len(js) == 0:
                continue
            a, b = t[i], t[i + 1]
            c, d = t[js], t[(js + 1) % k]
            delta = D[a, c] + D[b, d] - D[a, b] - D[c, d]
            evals += len(js)
            m = int(np.argmin(delta))
            if delta[m] < -1e-12:
                j = int(js[m])
                t[i + 1 : j + 1] = t[i + 1 : j + 1][::-1].copy()
                moves += 1
                moved = True
        if not moved:
            break
    _add(counters, "two_opt_moves", moves)
    _add(counters, "two_opt_evals", evals)
    return [int(x) for x in t]
