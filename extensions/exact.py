"""Exact optimum of the joint problem on small instances (Held-Karp style subset DP).

One DP table over (subset of candidates, last candidate) gives the shortest closed tour of every
subset. The joint optimum is the shortest tour among feasible subsets; the best two-phase answer
is the shortest tour among the feasible subsets of minimum size (an optimal set cover), i.e. the
most favourable two-phase result, so the measured decomposition error is a lower bound.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .tour import _add


def exact_small(Vis, areas: np.ndarray, tau: float, D: np.ndarray, counters: dict | None = None) -> dict:
    """Joint optimum and best two-phase answer, both exact; |V| <= 16 else ValueError.

    Returns {"joint": {"order", "length"}, "two_phase": {"order", "length", "k"}} with orders as
    candidate indices. The DP fixes the start at the lowest set bit of each mask. Raises
    ValueError when no subset meets tau. Counters: dp_states, transitions.

    O(2^n (n^2 + U)) time, U = number of distinct face masks; O(2^n n) memory; uses dense dp and parent tables indexed by (mask, last).
    """
    n = Vis.shape[1]
    if n > 16:
        raise ValueError("exact_small supports at most 16 candidates")
    if not 0 < tau <= 1:
        raise ValueError("tau must be in (0, 1]")
    total = float(areas.sum())
    size = 1 << n
    ar = np.arange(n)
    masks = np.arange(size)
    inmask = ((masks[:, None] >> ar) & 1).astype(bool)

    coo = sp.coo_matrix(Vis)
    nz = coo.data != 0
    face_mask = np.zeros(Vis.shape[0], dtype=np.int64)
    np.bitwise_or.at(face_mask, coo.row[nz], 1 << coo.col[nz].astype(np.int64))
    uniq, inv = np.unique(face_mask, return_inverse=True)
    uarea = np.bincount(inv, weights=areas)
    cov = np.zeros(size)
    for fm, a in zip(uniq, uarea):
        if fm:
            cov += a * ((masks & fm) != 0)
    feasible = cov >= tau * total - 1e-9 * total
    feasible[0] = False
    if not feasible.any():
        raise ValueError("no subset of candidates meets the coverage target")

    dp = np.full((size, n), np.inf)
    par = np.full((size, n), -1, dtype=np.int64)
    dp[1 << ar, ar] = 0.0
    transitions = 0
    for m in range(1, size):
        low = (m & -m).bit_length() - 1
        ks = np.flatnonzero(~inmask[m] & (ar > low))
        if len(ks) == 0:
            continue
        js = np.flatnonzero(inmask[m])
        cost = dp[m, js][:, None] + D[np.ix_(js, ks)]
        best = cost.argmin(axis=0)
        dp[m | (1 << ks), ks] = cost[best, np.arange(len(ks))]
        par[m | (1 << ks), ks] = js[best]
        transitions += len(js) * len(ks)

    lows = np.zeros(size, dtype=np.int64)
    lows[1:] = np.log2(masks[1:] & -masks[1:]).astype(np.int64)
    closed = dp + D[:, lows].T
    cyc = np.where(inmask.sum(axis=1) == 1, 0.0, closed.min(axis=1))

    def rebuild(m: int) -> list[int]:
        j = int(closed[m].argmin()) if inmask[m].sum() > 1 else int(lows[m])
        order = [j]
        while m & (m - 1):
            p = int(par[m, j])
            m ^= 1 << j
            j = p
            order.append(j)
        return order[::-1]

    sizes = inmask.sum(axis=1)
    mj = int(np.argmin(np.where(feasible, cyc, np.inf)))
    kmin = int(sizes[feasible].min())
    mt = int(np.argmin(np.where(feasible & (sizes == kmin), cyc, np.inf)))
    _add(counters, "dp_states", int(np.isfinite(dp).sum()))
    _add(counters, "transitions", transitions)
    return {
        "joint": {"order": rebuild(mj), "length": float(cyc[mj])},
        "two_phase": {"order": rebuild(mt), "length": float(cyc[mt]), "k": kmin},
    }
