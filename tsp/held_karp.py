"""Held-Karp: dynamic programming over subsets, O(n^2 * 2^n) time, O(n * 2^n) memory.

dp[S][j] = length of the shortest path that leaves `start`, visits exactly the set S (which does
not contain start) and ends at j in S. Answer = min_j dp[full][j] + D[j][start].
"""
from __future__ import annotations

import numpy as np

MAX_N = 16


def held_karp(D: np.ndarray, start: int = 0, counters: dict | None = None) -> list[int]:
    n = D.shape[0]
    if n > MAX_N:
        raise ValueError(f"Held-Karp is only for n <= {MAX_N} (got n = {n})")
    others = [v for v in range(n) if v != start]
    m = len(others)
    Do = D[np.ix_(others, others)]
    full = (1 << m) - 1

    dp = np.full((1 << m, m), np.inf)
    parent = np.full((1 << m, m), -1, dtype=np.int64)
    for i, v in enumerate(others):
        dp[1 << i][i] = D[start, v]

    states = 0
    for mask in range(1, full + 1):
        row = dp[mask]
        if not np.isfinite(row).any():
            continue
        # cand[k] = min_j row[j] + Do[j, k]
        tot = row[:, None] + Do
        best_j = np.argmin(tot, axis=0)
        cand = tot[best_j, np.arange(m)]
        for k in range(m):
            bit = 1 << k
            if mask & bit:
                continue
            nm = mask | bit
            states += 1
            if cand[k] < dp[nm][k]:
                dp[nm][k] = cand[k]
                parent[nm][k] = best_j[k]

    back = dp[full] + D[others, start]
    j = int(np.argmin(back))
    path, mask = [], full
    while j != -1:
        path.append(others[j])
        pj = int(parent[mask][j])
        mask ^= 1 << j
        j = pj
    if counters is not None:
        counters["heldkarp_transitions"] = states  # (subset, last) relaxations, not states
        counters["heldkarp_opt"] = float(back.min())
    return [start] + path[::-1]
