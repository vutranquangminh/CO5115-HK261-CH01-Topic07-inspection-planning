"""2-opt with neighbour lists.

A 2-opt move removes the edges (t[p], t[p+1]) and (t[q], t[q+1]) and adds (t[p], t[q]) and
(t[p+1], t[q+1]) by reversing the segment t[p+1..q]:

    delta = d(a,c) + d(b,d) - d(a,b) - d(c,d)   with a=t[p], b=t[p+1], c=t[q], d=t[q+1]

Neighbour lists: an improving move always has a new edge shorter than the removed edge next to
it, so trying c in increasing distance from a and stopping as soon as d(a,c) >= d(a,b) loses
no move, provided both directions (b after or before a) are tried. Capping that list at the
neighbour_k nearest vertices (default 10) is a heuristic: an improving move whose c lies further
away is missed, so the result is a local optimum of the restricted neighbourhood only (2-opt
NL10). neighbour_k=None scans all pairs and returns a true 2-opt local optimum.
"""
from __future__ import annotations

import numpy as np

EPS = 1e-10


def _neighbour_lists(D: np.ndarray, k: int) -> np.ndarray:
    k = min(k, D.shape[0] - 1)
    order = np.argsort(D, axis=1, kind="stable")
    # drop the vertex itself (distance 0) by index rather than assuming it is column 0
    nbrs = np.empty((D.shape[0], k), dtype=np.int64)
    for i in range(D.shape[0]):
        row = order[i]
        nbrs[i] = row[row != i][:k]
    return nbrs


def two_opt(
    D: np.ndarray,
    tour: list[int],
    neighbour_k: int | None = 10,
    max_rounds: int = 10_000,
    counters: dict | None = None,
) -> list[int]:
    n = len(tour)
    t = np.array(tour, dtype=np.int64)
    pos = np.empty(n, dtype=np.int64)
    pos[t] = np.arange(n)
    n_moves = 0
    n_evals = 0

    def reverse(i: int, j: int) -> None:
        """Reverse positions i..j (circularly) and update pos."""
        length = (j - i) % n + 1
        for s in range(length // 2):
            a, b = (i + s) % n, (j - s) % n
            t[a], t[b] = t[b], t[a]
            pos[t[a]] = a
            pos[t[b]] = b

    def move(p: int, q: int) -> None:
        reverse((p + 1) % n, q)

    if neighbour_k is None:
        # full O(n^2) scan per pass, kept as the reference for the report
        improved, rounds = True, 0
        while improved and rounds < max_rounds:
            improved, rounds = False, rounds + 1
            for p in range(n - 1):
                for q in range(p + 2, n if p > 0 else n - 1):
                    a, b, c, d = t[p], t[p + 1], t[q], t[(q + 1) % n]
                    n_evals += 1
                    delta = D[a, c] + D[b, d] - D[a, b] - D[c, d]
                    if delta < -EPS:
                        move(p, q)
                        n_moves += 1
                        improved = True
    else:
        nbrs = _neighbour_lists(D, neighbour_k)
        improved, rounds = True, 0
        while improved and rounds < max_rounds:
            improved, rounds = False, rounds + 1
            for a in range(n):
                for direction in (1, -1):
                    p = pos[a]
                    b = t[(p + direction) % n]
                    dab = D[a, b]
                    for c in nbrs[a]:
                        dac = D[a, c]
                        if dac >= dab - EPS:
                            break
                        q = pos[c]
                        d = t[(q + direction) % n]
                        if c == b or d == a:
                            continue
                        n_evals += 1
                        delta = dac + D[b, d] - dab - D[c, d]
                        if delta < -EPS:
                            if direction == 1:
                                move(p, q)            # edges (a,b),(c,d) in the forward direction
                            else:
                                move((q - 1) % n, (p - 1) % n)  # edges (d,c),(b,a)
                            n_moves += 1
                            improved = True
                            break
                    if improved and pos[a] != p:
                        break  # the tour changed around a, move on to the next vertex
    if counters is not None:
        counters["two_opt_moves"] = counters.get("two_opt_moves", 0) + n_moves
        counters["two_opt_evals"] = counters.get("two_opt_evals", 0) + n_evals
        counters["two_opt_rounds"] = counters.get("two_opt_rounds", 0) + rounds
    return t.tolist()
