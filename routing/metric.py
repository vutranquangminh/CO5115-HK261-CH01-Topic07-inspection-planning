"""Metric closure of a distance matrix (Floyd-Warshall)."""
from __future__ import annotations

import numpy as np


def metric_closure(D: np.ndarray, counters: dict | None = None, rtol: float = 1e-9) -> np.ndarray:
    """All-pairs shortest paths over the complete graph weighted by ``D``.

    The result is the largest matrix below ``D`` that satisfies the triangle inequality.
    Every entry is the length of a real route (a chain of the original legs), so the
    closure never invents a distance the UAV cannot fly.

    Invariant after pivot k: ``C[i, j]`` is the shortest i-j route whose intermediate
    points are all in {0..k}. Time O(n^3) (n vectorised pivots of O(n^2)), memory O(n^2).
    """
    C = np.array(D, dtype=float)
    if C.ndim != 2 or C.shape[0] != C.shape[1]:
        raise ValueError("D must be square")
    C = np.minimum(C, C.T)
    np.fill_diagonal(C, 0.0)
    before = C.copy()
    for k in range(len(C)):
        np.minimum(C, C[:, k : k + 1] + C[k : k + 1, :], out=C)
    if counters is not None:
        finite = np.isfinite(before)
        drop = np.where(finite, before - np.where(finite, C, 0.0), 0.0)
        scale = max(1.0, float(before[finite].max(initial=0.0)))
        counters["closure_updates"] = int((drop > rtol * scale).sum() // 2)
        counters["closure_max_reduction"] = float(drop.max(initial=0.0))
    return C


def max_triangle_violation(D: np.ndarray) -> float:
    """Largest ``D[i, j] - (D[i, k] + D[k, j])`` over all triples; <= 0 for a metric."""
    D = np.asarray(D, dtype=float)
    worst = -np.inf
    for k in range(len(D)):
        worst = max(worst, float((D - (D[:, k : k + 1] + D[k : k + 1, :])).max()))
    return worst
