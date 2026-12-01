import itertools

import numpy as np
import pytest
import scipy.sparse as sp

from setcover import (SetCoverInstance, greedy_naive, greedy_incremental, greedy_lazy,
                      prune_redundant, solve_ilp, solve_lp, vertex_cover_to_set_cover)


def random_instance(m, n, p, seed, unit=False):
    rng = np.random.default_rng(seed)
    vis = rng.random((m, n)) < p
    area = np.ones(n) if unit else rng.uniform(0.1, 2.0, n)
    return SetCoverInstance(sp.csr_matrix(vis), area)


def brute_force_opt(inst, tau):
    for k in range(0, inst.m + 1):
        for S in itertools.combinations(range(inst.m), k):
            if inst.is_feasible(S, tau):
                return k
    return None


def harmonic(d):
    return sum(1.0 / i for i in range(1, d + 1))


@pytest.mark.parametrize("seed", range(20))
@pytest.mark.parametrize("tau", [0.7, 0.9, 1.0])
@pytest.mark.parametrize("unit", [True, False])
def test_variants_identical_and_feasible(seed, tau, unit):
    inst = random_instance(40, 120, 0.06, seed, unit)
    a = greedy_naive(inst, tau)
    b = greedy_incremental(inst, tau)
    c = greedy_lazy(inst, tau)
    assert a.selected == b.selected == c.selected
    assert inst.is_feasible(a.selected, tau)
    assert c.counters["heap_pops"] >= c.k


@pytest.mark.parametrize("seed", range(15))
@pytest.mark.parametrize("tau", [0.8, 1.0])
def test_ilp_matches_brute_force_and_bounds(seed, tau):
    inst = random_instance(9, 25, 0.25, seed)
    opt = brute_force_opt(inst, tau)
    ilp = solve_ilp(inst, tau)
    lp = solve_lp(inst, tau)
    g = greedy_lazy(inst, tau)
    assert ilp.status == "optimal"
    assert round(ilp.objective) == opt
    assert inst.is_feasible(ilp.selected, tau)
    assert lp.objective <= ilp.objective + 1e-6
    assert ilp.objective <= g.k


@pytest.mark.parametrize("seed", range(15))
def test_greedy_within_harmonic_bound(seed):
    inst = random_instance(12, 40, 0.2, seed, unit=True)
    g = greedy_lazy(inst, 1.0, weights="count")
    opt = solve_ilp(inst, 1.0).objective
    delta = int(np.diff(inst.vis.indptr).max())
    assert g.k <= harmonic(delta) * opt + 1e-9
    assert g.k <= (np.log(inst.coverable().sum()) + 1) * opt + 1e-9


@pytest.mark.parametrize("seed", range(10))
@pytest.mark.parametrize("tau", [0.9, 1.0])
def test_prune_keeps_feasibility(seed, tau):
    inst = random_instance(40, 120, 0.08, seed)
    g = greedy_lazy(inst, tau)
    kept, removed = prune_redundant(inst, g.selected, tau)
    assert inst.is_feasible(kept, tau)
    assert len(kept) + removed == g.k


def test_greedy_worst_case_family():
    """Classic family where greedy uses t sets but OPT = 2 (ratio ~ log2(n)/2)."""
    t = 5
    n = 2 * (2 ** (t + 1) - 2)           # two rows, blocks of size 2,4,...,2^t per row
    rows_ = []
    col = 0
    blocks = []
    for i in range(1, t + 1):
        size = 2 ** i
        blocks.append(list(range(col, col + 2 * size)))
        col += 2 * size
    top = [b[: len(b) // 2] for b in blocks]
    bot = [b[len(b) // 2:] for b in blocks]
    sets = [sum(top, []), sum(bot, [])] + blocks
    vis = np.zeros((len(sets), n), dtype=bool)
    for i, s in enumerate(sets):
        vis[i, s] = True
    inst = SetCoverInstance(sp.csr_matrix(vis), np.ones(n))
    g = greedy_lazy(inst, 1.0, weights="count")
    assert solve_ilp(inst, 1.0).objective == 2
    assert g.k == t


def test_vertex_cover_reduction():
    rng = np.random.default_rng(0)
    for _ in range(10):
        nv = 7
        edges = [(u, v) for u in range(nv) for v in range(u + 1, nv) if rng.random() < 0.4]
        if not edges:
            continue
        best = min(k for k in range(nv + 1)
                   for S in itertools.combinations(range(nv), k)
                   if all(u in S or v in S for u, v in edges))
        inst = vertex_cover_to_set_cover(nv, edges)
        assert round(solve_ilp(inst, 1.0).objective) == best


def test_infeasible_tau_raises():
    with pytest.raises(ValueError):
        random_instance(5, 5, 0.5, 0).target(0.0)


# ---- frozen interface: set_cover(Vis, areas, tau, method) with Vis of shape (|F|, |V|) ----

from setcover import set_cover, METHODS  # noqa: E402


def frozen_instance(seed):
    rng = np.random.default_rng(seed)
    vis_fv = sp.csr_matrix(rng.random((80, 25)) < 0.12)   # (|F|, |V|)
    areas = rng.uniform(0.5, 2.0, 80)
    return vis_fv, areas


def coverable_fraction(vis_fv, areas, S):
    seen = np.asarray(vis_fv[:, S].sum(axis=1)).ravel() > 0
    cov = np.asarray(vis_fv.sum(axis=1)).ravel() > 0
    return areas[seen].sum() / areas[cov].sum()


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("tau", [0.9, 1.0])
def test_set_cover_all_methods_feasible(seed, tau):
    vis_fv, areas = frozen_instance(seed)
    sizes = {}
    for method in METHODS:
        c = {}
        S = set_cover(vis_fv, areas, tau, method, counters=c)
        assert all(0 <= v < vis_fv.shape[1] for v in S)
        assert len(set(S)) == len(S)
        assert coverable_fraction(vis_fv, areas, S) >= tau - 1e-9
        assert c["k"] == len(S)
        sizes[method] = len(S)
    assert sizes["greedy"] == sizes["lazy"] == sizes["incremental"]
    assert sizes["ilp"] <= min(sizes.values())


def test_set_cover_rejects_bad_input():
    vis_fv, areas = frozen_instance(0)
    with pytest.raises(ValueError):
        set_cover(vis_fv, areas, 1.0, "nope")
    with pytest.raises(ValueError):
        set_cover(vis_fv, areas[:-1], 1.0, "lazy")
    with pytest.raises(ValueError):
        set_cover(vis_fv, areas, 0.0, "lazy")


def test_set_cover_small_hand_case():
    # faces 0..5, viewpoints A..D; A sees {0,1,2}, B {2,3}, C {3,4,5}, D {1,4}: optimum {A, C}
    cols = {0: [0, 1, 2], 1: [2, 3], 2: [3, 4, 5], 3: [1, 4]}
    vis = np.zeros((6, 4), dtype=bool)
    for v, fs in cols.items():
        vis[fs, v] = True
    for method in METHODS:
        assert sorted(set_cover(sp.csr_matrix(vis), np.ones(6), 1.0, method)) == [0, 2]
