"""tsp/ (TV3): phase 2, a closed tour over the metric-closed distance matrix D.

Frozen signature (PLAN.md section 3):
    solve_tour(D, method, start=0) -> list[int]

The optional `counters` dict is filled with language-independent work counts (2-opt moves,
DP states, ...); the experiment runner passes it to any stage that declares it.
"""
from __future__ import annotations

from .christofides import christofides
from .double_tree import double_tree
from .held_karp import held_karp
from .lkh import lkh
from .nn import nearest_neighbor
from .two_opt import two_opt
from .utils import check_matrix, rotate_to_start, tour_length

METHODS = ("identity", "nn", "2opt", "lkh", "heldkarp", "christofides", "doubletree")


def solve_tour(D, method: str, start: int = 0, counters: dict | None = None, **kw) -> list[int]:
    """Return a permutation of 0..k-1 starting at `start` (the start is not repeated at the end)."""
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}, got {method!r}")
    if kw and method not in ("2opt", "lkh"):
        raise TypeError(f"method {method!r} takes no options, got {sorted(kw)}")
    D = check_matrix(D)
    n = D.shape[0]
    if counters is None:
        counters = {}
    if n <= 3 or method == "identity":  # identity: baseline order 0..k-1, used by the runner configs
        tour = rotate_to_start(list(range(n)), start)
        counters["tour_length"] = tour_length(D, tour)
        return tour

    if method == "nn":
        tour = nearest_neighbor(D, start, counters)
    elif method == "2opt":
        # starts from nearest neighbour by default; init= may name another method or give a tour
        init = kw.pop("init", "nn")
        init_tour = solve_tour(D, init, start, counters) if isinstance(init, str) else list(init)
        tour = two_opt(D, init_tour, counters=counters, **kw)
    elif method == "heldkarp":
        tour = held_karp(D, start, counters)
    elif method == "doubletree":
        tour = double_tree(D, start, counters)
    elif method == "christofides":
        tour = christofides(D, start, counters)
    elif method == "lkh":
        tour = lkh(D, start, counters, **kw)
    else:
        raise ValueError(f"method must be one of {METHODS}, got {method!r}")

    tour = rotate_to_start(tour, start)
    counters["tour_length"] = tour_length(D, tour)
    return tour


__all__ = ["solve_tour", "tour_length", "METHODS"]
