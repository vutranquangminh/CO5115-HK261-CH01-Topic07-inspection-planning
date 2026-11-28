from __future__ import annotations

import numpy as np


def check_matrix(D) -> np.ndarray:
    D = np.asarray(D, dtype=float)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"D must be a square matrix, got shape {D.shape}")
    if not np.all(np.isfinite(D)):
        raise ValueError("D contains inf/nan: some viewpoint pair is unreachable, check routing/")
    if not np.allclose(D, D.T):
        raise ValueError("D is not symmetric")
    return D


def tour_length(D: np.ndarray, tour: list[int]) -> float:
    t = np.asarray(tour)
    return float(D[t, np.roll(t, -1)].sum())


def rotate_to_start(tour: list[int], start: int) -> list[int]:
    i = tour.index(start)
    return tour[i:] + tour[:i]


def is_metric(D: np.ndarray, tol: float = 1e-9) -> bool:
    """Triangle inequality check, O(n^3) time and O(n^2) memory; used by the unit tests."""
    n = D.shape[0]
    for m in range(n):
        if np.any(D > D[:, [m]] + D[[m], :] + tol):
            return False
    return True
