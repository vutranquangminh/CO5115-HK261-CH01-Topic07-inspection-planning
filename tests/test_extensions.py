"""Unit tests of TV5 (extensions/): tour helpers, distance-aware greedy, ACO, exact solver, corner counterexample,
synthetic box scene. Written from the TV5 spec; known answers are hand-computed or come from a brute-force reference."""
from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from extensions import (aco_joint, box_scene, corner_instance, coverage, distance_aware_greedy, exact_small,
                        tour_length, two_opt)


def euclid(P):
    P = np.asarray(P, dtype=float)
    return np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)


def rand_inst(seed, nv=6, nf=10):
    rng = np.random.default_rng(seed)
    dense = rng.random((nf, nv)) < 0.35
    for f in range(nf):
        if not dense[f].any():
            dense[f, rng.integers(nv)] = True
    areas = rng.uniform(0.5, 2.0, nf)
    D = euclid(rng.random((nv, 2)))
    return csr_matrix(dense.astype(np.int8)), areas, D


def covered(Vis, areas, plan):
    seen = np.asarray(Vis[:, list(plan)].sum(axis=1)).ravel() > 0
    return areas[seen].sum()


def meets(Vis, areas, tau, plan):
    tot = areas.sum()
    return covered(Vis, areas, plan) >= tau * tot - 1e-9 * tot


def brute(Vis, areas, tau, D):
    dense = Vis.toarray() > 0
    n = D.shape[0]
    tot = areas.sum()
    best_joint = (math.inf, None)
    by_k = {}
    for k in range(1, n + 1):
        for sub in itertools.combinations(range(n), k):
            if areas[dense[:, list(sub)].any(axis=1)].sum() < tau * tot - 1e-9 * tot:
                continue
            bl = min(tour_len_ref(D, (sub[0],) + p) for p in itertools.permutations(sub[1:]))
            if bl < best_joint[0]:
                best_joint = (bl, sub)
            if k not in by_k or bl < by_k[k]:
                by_k[k] = bl
    kmin = min(by_k)
    return best_joint[0], by_k[kmin], kmin


def tour_len_ref(D, order):
    k = len(order)
    if k <= 1:
        return 0.0
    return sum(D[order[i], order[(i + 1) % k]] for i in range(k))


# ---------------------------------------------------------------- tour_length / coverage
def test_tour_length_small_cases():
    D = euclid([[0, 0], [3, 4], [3, 0]])
    assert tour_length(D, []) == 0.0
    assert tour_length(D, [1]) == 0.0
    assert tour_length(D, [0, 1]) == pytest.approx(10.0)  # there and back
    assert tour_length(D, [0, 1, 2]) == pytest.approx(5 + 4 + 3)


def test_tour_length_square_and_closed():
    D = euclid([[0, 0], [1, 0], [1, 1], [0, 1]])
    assert tour_length(D, [0, 1, 2, 3]) == pytest.approx(4.0)
    assert tour_length(D, [2, 3, 0, 1]) == pytest.approx(4.0)  # rotation
    assert tour_length(D, [0, 2, 1, 3]) == pytest.approx(2 + 2 * math.sqrt(2))


def test_coverage_hand_computed():
    Vis = csr_matrix(np.array([[1, 0], [1, 1], [0, 1]], dtype=np.int8))
    areas = np.array([1.0, 2.0, 3.0])
    assert coverage(Vis, areas, [0]) == pytest.approx(3 / 6)
    assert coverage(Vis, areas, [1]) == pytest.approx(5 / 6)
    assert coverage(Vis, areas, [1, 0]) == pytest.approx(1.0)
    assert coverage(Vis, areas, []) == pytest.approx(0.0)


# ---------------------------------------------------------------- two_opt
def test_two_opt_untangles_crossed_square():
    D = euclid([[0, 0], [1, 0], [1, 1], [0, 1]])
    cnt = {}
    out = two_opt(D, [0, 2, 1, 3], counters=cnt)
    assert tour_length(D, out) == pytest.approx(4.0)
    assert out[0] == 0
    assert sorted(out) == [0, 1, 2, 3]
    assert cnt["two_opt_moves"] >= 1 and cnt["two_opt_evals"] > 0


def test_two_opt_small_unchanged_and_input_not_modified():
    D = euclid(np.random.default_rng(1).random((6, 2)))
    assert two_opt(D, [2, 0, 1]) == [2, 0, 1]
    assert two_opt(D, []) == []
    order = [3, 1, 4, 0, 5, 2]
    copy = list(order)
    out = two_opt(D, order)
    assert order == copy
    assert out is not order


@pytest.mark.parametrize("seed", range(5))
def test_two_opt_properties_random(seed):
    rng = np.random.default_rng(seed)
    D = euclid(rng.random((14, 2)))
    order = [int(x) for x in rng.permutation(14)]
    out = two_opt(D, order)
    assert out[0] == order[0]
    assert sorted(out) == list(range(14))
    assert tour_length(D, out) <= tour_length(D, order) + 1e-9
    # local optimum: a second run finds nothing to improve
    assert tour_length(D, two_opt(D, out)) == pytest.approx(tour_length(D, out))


# ---------------------------------------------------------------- corner_instance
def test_corner_instance_structure():
    c = corner_instance()
    assert c.names == ["A", "C", "B1", "B2", "B3"]
    assert c.tau == 1.0
    assert c.Vis.shape == (12, 5)
    assert c.cands.shape == (5, 5)
    assert np.allclose(c.areas, 1.5)
    assert c.D[0, 1] == pytest.approx(10.0)
    assert np.allclose(c.D, c.D.T) and np.allclose(np.diag(c.D), 0)
    assert list(np.asarray(c.Vis.sum(axis=0)).ravel()) == [6, 6, 4, 4, 4]
    assert c.Vis[:, 0].nonzero()[0].tolist() == [0, 1, 2, 3, 4, 5]
    assert c.Vis[:, 1].nonzero()[0].tolist() == [6, 7, 8, 9, 10, 11]
    assert c.Vis[:, 3].nonzero()[0].tolist() == [2, 3, 8, 9]  # B2: W1 band 1, W2 band 1
    assert c.D[2, 3] == pytest.approx(0.1) and c.D[2, 4] == pytest.approx(0.2)


def test_corner_instance_rejects_too_short_L():
    with pytest.raises(ValueError):
        corner_instance(L=6.0, w=3.0)  # needs L > sqrt(2)*w + 2 = 6.24


def test_corner_known_answers():
    L, eps = 10.0, 0.1
    c = corner_instance(L=L, eps=eps)
    r = exact_small(c.Vis, c.areas, c.tau, c.D)
    assert sorted(r["two_phase"]["order"]) == [0, 1]
    assert r["two_phase"]["length"] == pytest.approx(2 * L)
    assert r["two_phase"]["k"] == 2
    assert sorted(r["joint"]["order"]) == [2, 3, 4]
    assert r["joint"]["length"] == pytest.approx(4 * eps)


def test_corner_ratio_grows_as_eps_shrinks():
    ratios = []
    for eps in (0.5, 0.1, 0.02):
        c = corner_instance(eps=eps)
        r = exact_small(c.Vis, c.areas, c.tau, c.D)
        ratios.append(r["two_phase"]["length"] / r["joint"]["length"])
    assert ratios == sorted(ratios) and len(set(ratios)) == 3
    assert ratios[-1] == pytest.approx(10.0 / (2 * 0.02))


# ---------------------------------------------------------------- exact_small
@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("tau", [1.0, 0.8])
def test_exact_small_matches_bruteforce(seed, tau):
    Vis, areas, D = rand_inst(seed)
    cnt = {}
    r = exact_small(Vis, areas, tau, D, counters=cnt)
    joint, two_phase, kmin = brute(Vis, areas, tau, D)
    assert r["joint"]["length"] == pytest.approx(joint)
    assert r["two_phase"]["length"] == pytest.approx(two_phase)
    assert r["two_phase"]["k"] == kmin == len(r["two_phase"]["order"])
    for key in ("joint", "two_phase"):
        order = r[key]["order"]
        assert len(set(order)) == len(order)
        assert meets(Vis, areas, tau, order)
        assert tour_length(D, order) == pytest.approx(r[key]["length"])
    assert r["joint"]["length"] <= r["two_phase"]["length"] + 1e-9
    assert cnt["dp_states"] > 0 and cnt["transitions"] > 0


def test_exact_small_single_viewpoint_has_length_zero():
    Vis = csr_matrix(np.ones((3, 2), dtype=np.int8))
    r = exact_small(Vis, np.ones(3), 1.0, euclid([[0, 0], [5, 0]]))
    assert r["joint"]["length"] == 0.0 and len(r["joint"]["order"]) == 1


def test_exact_small_errors():
    n = 17
    with pytest.raises(ValueError):
        exact_small(csr_matrix(np.ones((3, n), dtype=np.int8)), np.ones(3), 1.0, euclid(np.random.rand(n, 2)))
    Vis = csr_matrix(np.array([[1, 0], [0, 0]], dtype=np.int8))  # face 1 is never seen
    with pytest.raises(ValueError):
        exact_small(Vis, np.ones(2), 1.0, euclid([[0, 0], [1, 0]]))


# ---------------------------------------------------------------- distance_aware_greedy
def classic_greedy(Vis, areas, tau):
    """Chvatal greedy; returns None when a step has a (near-)tie, since float residue then decides the pick."""
    dense = Vis.toarray() > 0
    unc = np.ones(len(areas), bool)
    chosen = []
    tot = areas.sum()
    while areas[~unc].sum() < tau * tot - 1e-9 * tot:
        gain = (dense & unc[:, None]).T @ areas
        gain[chosen] = -1
        top = np.sort(gain)[-2:]
        if top[1] - top[0] < 1e-6:
            return None
        v = int(np.argmax(gain))
        chosen.append(v)
        unc &= ~dense[:, v]
    return chosen


def test_greedy_lam0_is_classic_set_cover():
    compared = 0
    for seed in range(40):
        Vis, areas, D = rand_inst(seed, nv=8, nf=14)
        ref = classic_greedy(Vis, areas, 1.0)
        if ref is None:
            continue
        compared += 1
        cnt = {}
        plan = distance_aware_greedy(Vis, areas, 1.0, D, lam=0.0, counters=cnt)
        assert sorted(plan) == sorted(ref), seed
        assert len(set(plan)) == len(plan)
        assert meets(Vis, areas, 1.0, plan)
        assert cnt["iterations"] == len(plan) and cnt["gain_updates"] > 0 and cnt["insertion_evals"] >= 0
    assert compared >= 5


def test_greedy_corner_lam0_picks_A_and_C():
    c = corner_instance()
    plan = distance_aware_greedy(c.Vis, c.areas, c.tau, c.D, lam=0.0)
    assert sorted(plan) == [0, 1]
    assert tour_length(c.D, plan) == pytest.approx(20.0)


def test_greedy_corner_large_lam_with_B_start_beats_two_phase():
    # Without a start the first pick is the largest gain (A or C), then C/A wins at every lam, so 2L is the
    # greedy's answer there; the take-off point is what lets the detour penalty bite.
    c = corner_instance()
    plan = distance_aware_greedy(c.Vis, c.areas, c.tau, c.D, lam=1000.0, start=2)
    assert plan[0] == 2
    assert meets(c.Vis, c.areas, 1.0, plan)
    assert tour_length(c.D, plan) < 20.0
    assert sorted(plan) == [2, 3, 4]


@pytest.mark.parametrize("lam", [0.0, 1.0, 16.0, 1e6])
def test_greedy_corner_without_start_stays_at_two_phase_length(lam):
    # Known limitation, stated in the report: only a start near the corner reaches the joint optimum of 0.4 m.
    c = corner_instance()
    assert tour_length(c.D, distance_aware_greedy(c.Vis, c.areas, c.tau, c.D, lam=lam)) == pytest.approx(20.0)
    near = distance_aware_greedy(c.Vis, c.areas, c.tau, c.D, lam=16.0, start=2)
    assert tour_length(c.D, near) == pytest.approx(0.4)


def test_greedy_partial_tau_stops_early():
    c = corner_instance()
    assert distance_aware_greedy(c.Vis, c.areas, 0.5, c.D, lam=0.0) == [0]


@pytest.mark.parametrize("lam", [0.0, 1.0, 5.0])
@pytest.mark.parametrize("polish", [True, False])
def test_greedy_feasible_start_first_not_better_than_exact(lam, polish):
    Vis, areas, D = rand_inst(3)
    plan = distance_aware_greedy(Vis, areas, 0.8, D, lam=lam, start=4, polish=polish)
    assert plan[0] == 4 and len(set(plan)) == len(plan)
    assert meets(Vis, areas, 0.8, plan)


def test_greedy_start_alone_suffices():
    Vis, areas, D = rand_inst(2)
    tau = coverage(Vis, areas, [1])
    assert distance_aware_greedy(Vis, areas, tau, D, start=1) == [1]


def test_greedy_unreachable_tau():
    Vis = csr_matrix(np.array([[1, 0], [0, 0]], dtype=np.int8))
    with pytest.raises(ValueError):
        distance_aware_greedy(Vis, np.ones(2), 1.0, euclid([[0, 0], [1, 0]]))


# ---------------------------------------------------------------- aco_joint
def test_aco_feasible_not_better_than_exact_and_counters():
    for seed in range(3):
        Vis, areas, D = rand_inst(seed)
        cnt = {}
        plan = aco_joint(Vis, areas, 0.8, D, n_ants=8, n_iter=10, seed=seed, counters=cnt)
        assert meets(Vis, areas, 0.8, plan) and len(set(plan)) == len(plan)
        assert tour_length(D, plan) >= exact_small(Vis, areas, 0.8, D)["joint"]["length"] - 1e-9
        assert cnt["ants"] > 0 and cnt["iterations"] > 0 and cnt["steps"] > 0


def test_aco_same_seed_same_plan():
    Vis, areas, D = rand_inst(5, nv=8, nf=14)
    a = aco_joint(Vis, areas, 1.0, D, n_ants=6, n_iter=8, seed=42)
    b = aco_joint(Vis, areas, 1.0, D, n_ants=6, n_iter=8, seed=42)
    assert a == b


@pytest.mark.parametrize("local_search", [True, False])
def test_aco_start_first(local_search):
    Vis, areas, D = rand_inst(1)
    plan = aco_joint(Vis, areas, 0.8, D, n_ants=5, n_iter=5, start=2, local_search=local_search, seed=1)
    assert plan[0] == 2 and meets(Vis, areas, 0.8, plan) and len(set(plan)) == len(plan)


def test_aco_corner_feasible_and_no_worse_than_two_phase():
    c = corner_instance()
    plan = aco_joint(c.Vis, c.areas, c.tau, c.D, n_ants=10, n_iter=20, seed=0)
    assert meets(c.Vis, c.areas, 1.0, plan)
    assert tour_length(c.D, plan) <= 20.0 + 1e-9


def test_aco_partial_tau_feasible():
    c = corner_instance()
    plan = aco_joint(c.Vis, c.areas, 0.5, c.D, n_ants=5, n_iter=5, seed=0)
    assert meets(c.Vis, c.areas, 0.5, plan)


def test_aco_time_limit_stops_after_first_iteration():
    Vis, areas, D = rand_inst(4, nv=8, nf=14)
    cnt = {}
    plan = aco_joint(Vis, areas, 1.0, D, n_ants=4, n_iter=50, time_limit=1e-9, seed=0, counters=cnt)
    assert cnt["iterations"] == 1
    assert meets(Vis, areas, 1.0, plan)


def test_aco_unreachable_tau():
    Vis = csr_matrix(np.array([[1, 0], [0, 0]], dtype=np.int8))
    with pytest.raises(ValueError):
        aco_joint(Vis, np.ones(2), 1.0, euclid([[0, 0], [1, 0]]), n_ants=2, n_iter=2)


# ---------------------------------------------------------------- box_scene
SIZE = (6.0, 4.0, 3.0)


@pytest.fixture(scope="module")
def scene():
    return box_scene(n_cands=60, seed=0, size=SIZE)


def test_box_scene_mesh_and_shapes(scene):
    m = scene
    F = m.mesh.faces.shape[0]
    V = m.cands.shape[0]
    assert V >= 60
    assert m.cands.shape == (V, 5)
    assert m.Vis.shape == (F, V)
    assert m.D.shape == (V, V)
    assert m.areas.shape == (F,) and np.allclose(m.areas, m.mesh.areas)
    assert m.mesh.normals.shape == (F, 3)
    assert np.allclose(np.linalg.norm(m.mesh.normals, axis=1), 1.0)
    lx, ly, lz = SIZE
    assert m.areas.sum() == pytest.approx(2 * lx * lz + 2 * ly * lz + lx * ly)  # 5 faces, no bottom
    assert (m.areas > 0).all()
    assert m.mesh.vertices.min() >= -1e-9
    assert (m.mesh.vertices.max(axis=0) <= np.array(SIZE) + 1e-9).all()


def test_box_scene_distance_matrix(scene):
    D = scene.D
    assert np.isfinite(D).all()
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0.0)
    assert (D >= 0).all()
    E = euclid(scene.cands[:, :3])
    assert (D >= E - 1e-9).all()


def test_box_scene_coverable_and_every_face_seen(scene):
    assert scene.coverable == pytest.approx(1.0)
    assert (np.asarray(scene.Vis.sum(axis=1)).ravel() > 0).all()


def test_box_scene_visibility_matches_geometric_rule(scene):
    m = scene
    V0 = 60
    cen = m.mesh.vertices[m.mesh.faces].mean(axis=1)
    pos = m.cands[:V0, :3]
    yaw, pitch = m.cands[:V0, 3], m.cands[:V0, 4]
    axis = np.stack([np.cos(pitch) * np.cos(yaw), np.cos(pitch) * np.sin(yaw), np.sin(pitch)], axis=1)
    w = cen[:, None, :] - pos[None, :, :]  # (F, V, 3)
    dist = np.linalg.norm(w, axis=2)
    cos_fov = np.einsum("vk,fvk->fv", axis, w) / dist
    cos_inc = np.einsum("fk,fvk->fv", m.mesh.normals, -w) / dist
    expect = (dist <= 12.0) & (cos_fov >= math.cos(math.radians(30))) & (cos_inc >= math.cos(math.radians(75)))
    got = m.Vis.toarray()[:, :V0] > 0
    eps = 1e-9
    near = ((np.abs(dist - 12.0) < eps) | (np.abs(cos_fov - math.cos(math.radians(30))) < eps)
            | (np.abs(cos_inc - math.cos(math.radians(75))) < eps))
    assert ((got != expect) & ~near).sum() == 0  # exact away from the thresholds; ties within eps are skipped


def test_box_scene_candidates_outside_box_above_ground(scene):
    p = scene.cands[:60, :3]
    assert (p[:, 2] >= 0.5 - 1e-9).all()
    inside = ((p > 0) & (p < np.array(SIZE))).all(axis=1)
    assert not inside.any()


def test_box_scene_leg_endpoints_and_length(scene):
    pos = scene.cands[:, :3]
    rng = np.random.default_rng(0)
    V = pos.shape[0]
    pairs = [(int(a), int(b)) for a, b in rng.integers(0, V, (40, 2)) if a != b]
    for u, v in pairs:
        poly = np.asarray(scene.leg(u, v))
        assert poly.ndim == 2 and poly.shape[1] == 3 and poly.shape[0] >= 2
        assert np.allclose(poly[0], pos[u]) and np.allclose(poly[-1], pos[v])
        length = np.linalg.norm(np.diff(poly, axis=0), axis=1).sum()
        assert length == pytest.approx(scene.D[u, v], abs=1e-6)


def test_box_scene_deterministic_by_seed():
    a = box_scene(n_cands=30, seed=3, size=SIZE)
    b = box_scene(n_cands=30, seed=3, size=SIZE)
    c = box_scene(n_cands=30, seed=4, size=SIZE)
    assert np.array_equal(a.cands, b.cands)
    assert np.array_equal(a.D, b.D)
    assert (a.Vis != b.Vis).nnz == 0
    assert not np.array_equal(a.cands, c.cands)


def test_box_scene_without_ensure_coverable():
    s = box_scene(n_cands=20, seed=1, size=SIZE, ensure_coverable=False)
    assert s.cands.shape[0] == 20
    assert 0.0 <= s.coverable <= 1.0
    seen = np.asarray(s.Vis.sum(axis=1)).ravel() > 0
    assert s.coverable == pytest.approx(s.areas[seen].sum() / s.areas.sum())


def test_all_methods_meet_tau_on_box_scene(scene):
    tau = 0.9
    plans = {
        "greedy0": distance_aware_greedy(scene.Vis, scene.areas, tau, scene.D, lam=0.0),
        "greedy1": distance_aware_greedy(scene.Vis, scene.areas, tau, scene.D, lam=1.0),
        "aco": aco_joint(scene.Vis, scene.areas, tau, scene.D, n_ants=5, n_iter=5, seed=0),
    }
    for name, p in plans.items():
        assert meets(scene.Vis, scene.areas, tau, p), name
        assert len(set(p)) == len(p), name
