import itertools
import os

import numpy as np
import pytest

from tsp import solve_tour, tour_length
from tsp.utils import is_metric


def random_D(n, seed):
    rng = np.random.default_rng(seed)
    P = rng.random((n, 3))  # uniform points in the unit cube, Euclidean distances
    return np.linalg.norm(P[:, None] - P[None], axis=-1)


def brute_force(D, start=0):
    n = len(D)
    rest = [v for v in range(n) if v != start]
    return min(tour_length(D, [start, *p]) for p in itertools.permutations(rest))


def assert_valid(tour, n, start):
    assert sorted(tour) == list(range(n))
    assert tour[0] == start


@pytest.mark.parametrize("seed", range(5))
def test_heldkarp_matches_brute_force(seed):
    D = random_D(8, seed)
    tour = solve_tour(D, "heldkarp", start=3)
    assert_valid(tour, 8, 3)
    assert tour_length(D, tour) == pytest.approx(brute_force(D, 3))


@pytest.mark.parametrize("seed", range(10))
def test_bounds_against_opt(seed):
    D = random_D(12, seed)
    assert is_metric(D)
    opt = tour_length(D, solve_tour(D, "heldkarp"))
    for method, bound in [("nn", None), ("2opt", None), ("doubletree", 2.0), ("christofides", 1.5)]:
        c = {}
        tour = solve_tour(D, method, counters=c)
        assert_valid(tour, 12, 0)
        L = tour_length(D, tour)
        assert L >= opt - 1e-9
        if bound:
            assert L <= bound * opt + 1e-9, method


@pytest.mark.parametrize("k", [None, 5, 10])
def test_two_opt_improves_nn(k):
    D = random_D(200, 0)
    nn = tour_length(D, solve_tour(D, "nn"))
    c = {}
    two = tour_length(D, solve_tour(D, "2opt", neighbour_k=k, counters=c))
    assert two < nn
    assert c["two_opt_moves"] > 0


def test_two_opt_removes_crossing():
    # unit square: the tour 0-2-1-3 has two crossing diagonals
    P = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    D = np.linalg.norm(P[:, None] - P[None], axis=-1)
    from tsp.two_opt import two_opt
    tour = two_opt(D, [0, 2, 1, 3], neighbour_k=None)
    assert tour_length(D, tour) == pytest.approx(4.0)


@pytest.mark.skipif(not os.environ.get("LKH_BIN"), reason="needs LKH_BIN")
def test_lkh_reaches_opt_small():
    D = random_D(12, 1)
    opt = tour_length(D, solve_tour(D, "heldkarp"))
    assert tour_length(D, solve_tour(D, "lkh", runs=5)) == pytest.approx(opt, rel=1e-3)


def _best_two_opt_delta(D, tour):
    n = len(tour)
    return min(D[tour[p], tour[q]] + D[tour[p + 1], tour[(q + 1) % n]]
               - D[tour[p], tour[p + 1]] - D[tour[q], tour[(q + 1) % n]]
               for p in range(n - 1) for q in range(p + 2, n if p > 0 else n - 1))


def test_full_two_opt_is_a_local_optimum():
    # neighbour_k=None must leave no improving move; the NL10 default may (see two_opt.py)
    for seed in range(3):
        D = random_D(60, seed)
        tour = solve_tour(D, "2opt", neighbour_k=None)
        assert _best_two_opt_delta(D, tour) > -1e-9


def test_unknown_method_and_options_are_rejected():
    with pytest.raises(ValueError):
        solve_tour(random_D(3, 0), "nonsense")       # also on the n <= 3 shortcut
    with pytest.raises(TypeError):
        solve_tour(random_D(6, 0), "nn", bogus=1)
