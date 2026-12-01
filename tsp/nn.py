from __future__ import annotations

import numpy as np


def nearest_neighbor(D: np.ndarray, start: int = 0, counters: dict | None = None) -> list[int]:
    """Nearest neighbour, O(n^2). No constant-factor bound: O(log n) * OPT in the worst case."""
    n = D.shape[0]
    visited = np.zeros(n, dtype=bool)
    tour = [start]
    visited[start] = True
    cur = start
    for _ in range(n - 1):
        row = np.where(visited, np.inf, D[cur])
        cur = int(np.argmin(row))
        visited[cur] = True
        tour.append(cur)
    if counters is not None:
        counters["nn_steps"] = n - 1
    return tour
