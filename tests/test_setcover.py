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


@pytest.mark.parametrize("method", ["greedy", "lazy", "incremental", "lp", "ilp"])
def test_global_and_coverable_are_distinct(method):
    from setcover import set_cover

    counts = {}
    assert set_cover([[1], [0]], [1, 3], 0.95, method, counts) == [0]
    assert counts["coverable_fraction"] == counts["coverage_global"] == 0.25
    assert counts["covered_fraction_of_coverable"] == 1
    assert not counts["global_target_feasible"]
    assert not counts["global_target_met"]


def test_possible_global_target_can_be_missed():
    from setcover import set_cover

    counts = {}
    set_cover([[1, 0], [0, 1], [0, 0]], [92, 4, 4], 0.95, "lazy", counts)
    assert counts["global_target_feasible"] and not counts["global_target_met"]
    assert counts["coverage_global"] == pytest.approx(0.92)


def test_invalid_area_and_empty_visibility():
    from setcover import set_cover

    for area in (np.nan, np.inf, -1):
        with pytest.raises(ValueError):
            set_cover([[1]], [area], 1, "lazy")
    with pytest.raises(ValueError, match="no coverable"):
        set_cover([[0]], [1], 1, "ilp")


def test_full_cover_includes_small_faces():
    inst = SetCoverInstance(sp.eye(2), [1, 1e-12])
    assert not inst.is_feasible([0], 1.0)


@pytest.mark.parametrize("dual", [None, 0.0, 0.5])
def test_interrupted_solves_cannot_certify_optimum(monkeypatch, dual):
    from types import SimpleNamespace
    from setcover import ILPNotCertified, set_cover
    from setcover.real_study import measure

    result = SimpleNamespace(status=1, x=np.ones(1), fun=1, mip_dual_bound=dual)
    monkeypatch.setattr("setcover.ilp.milp", lambda *args, **kwargs: result)
    counts = {}
    with pytest.raises(ILPNotCertified, match="time_limit") as err:
        set_cover([[1]], [1], 1, "ilp", counts)
    assert err.value.result.status == "time_limit"
    assert err.value.result.selected == [0]
    assert counts["ilp_status"] == "time_limit"
    if dual is None:
        assert np.isnan(counts["ilp_bound"])
    else:
        assert counts["ilp_bound"] == dual
    row = measure(sp.eye(1), [1], 1, 1)
    assert row["gap_pct"] is None and np.isnan(row["lp_bound"])
    with pytest.raises(RuntimeError, match="LP relaxation failed"):
        set_cover([[1]], [1], 1, "lp")
    result.x = None
    assert solve_ilp(SetCoverInstance(sp.eye(1), [1])).status == "time_limit"


def test_real_study_gap_uses_same_visibility_and_certified_optimum():
    from setcover.real_study import measure

    # A wins the first greedy step, but B and C alone cover all six faces.
    vis = sp.csr_matrix([[1, 1, 0], [1, 1, 0], [1, 0, 1], [1, 0, 1], [0, 1, 0], [0, 0, 1]])
    row = measure(vis, np.ones(6), 1, 10)
    assert row["k"] == 3 and row["k_ilp"] == 2
    assert row["lp_bound"] == pytest.approx(2)
    assert row["gap_pct"] == pytest.approx(50)
    assert row["coverage_global"] == row["ilp_global"] == 1


@pytest.mark.parametrize("method", ["greedy", "lazy", "incremental", "lp"])
def test_partial_area_with_slivers(method):
    # The 4998 slivers inflate the first column's rounded weight enough to stop early.
    areas = np.full(5000, 1e-16)
    areas[0] = 0.95 - 2e-9
    areas[1] = 1 - areas[0] - areas[2:].sum()
    vis = np.zeros((5000, 2), dtype=bool)
    vis[:, 0] = True
    vis[1, 0] = False
    vis[1, 1] = True
    inst = SetCoverInstance(vis.T, areas)
    assert not inst.is_feasible([0], 0.95)
    assert set(set_cover(vis, areas, 0.95, method, prune=True)) == {0, 1}


def test_real_summary_retains_missing_certificates():
    from setcover.real_study import summarize_rows

    common = dict(mesh="fixture", tau=0.95, k=3, coverage_global=0.8,
                  coverable_fraction=0.84, covered_fraction_of_coverable=0.96,
                  global_target_feasible=False, global_target_met=False)
    rows = [dict(common, seed=0, ilp_status="optimal", k_ilp=2, ilp_global=0.8,
                 gap_pct=50, lp_status="time_limit", lp_bound=float("nan")),
            dict(common, seed=1, ilp_status="time_limit", k_ilp=3, ilp_global=0.8,
                 gap_pct=None, lp_status="optimal", lp_bound=1.5)]
    summary, complete = summarize_rows(rows, dict(meshes=["fixture"], taus=[0.95], seeds=30))
    assert not complete
    row = summary[0]
    assert row["n_total"] == 2
    assert row["n_certified"] == row["n_lp_certified"] == 1
    assert row["gap_pct"] == "50.0000 [50.0000, 50.0000]"
    assert row["lp_bound"] == "1.5000 [1.5000, 1.5000]"
    assert row["n_eff"] == 1
    assert "p_holm" not in row



def test_pipeline_mode_passes_config_and_keeps_outputs_separate(tmp_path, monkeypatch):
    import csv
    import json
    import sys
    from types import SimpleNamespace
    from setcover.real_study import main

    cfg = dict(meshes=[dict(name="fixture", path="fixture.stl")],
               seeds=list(range(10, 40)), tau=0.95, budget_seconds=10)
    config = tmp_path / "pipeline.yaml"
    config.write_text(json.dumps(cfg))  # JSON is valid YAML.
    seen = []

    def prepare(mesh, seed, pipeline, stages):
        assert pipeline == cfg
        assert mesh == cfg["meshes"][0]
        seen.append(seed)
        return SimpleNamespace(vis=sp.eye(1), areas=np.ones(1))

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["real_study", "--pipeline-config", str(config)])
    monkeypatch.setattr("experiments.runner.default_stages", lambda: {})
    monkeypatch.setattr("experiments.runner.prepare_instance", prepare)
    main()
    assert seen == cfg["seeds"]
    out = tmp_path / "results/tv2"
    assert not (out / "real.csv").exists()
    with (out / "pipeline_summary.csv").open() as f:
        row = next(csv.DictReader(f))
    assert row["n_certified"] == row["n_lp_certified"] == "30"
    assert row["complete_ilp_pairs"] == "True"


def test_write_csv_accepts_rows_with_different_counters(tmp_path):
    import csv

    from setcover.study import write_csv

    write_csv([{"method": "naive", "a": 1}, {"method": "lazy", "b": 2}], tmp_path / "x.csv")
    with (tmp_path / "x.csv").open() as f:
        assert list(csv.DictReader(f)) == [{"method": "naive", "a": "1", "b": ""},
                                           {"method": "lazy", "a": "", "b": "2"}]


def test_prune_study_on_the_hand_example():
    from setcover.prune_study import exact_sign_flip_p, holm, measure

    vis = np.zeros((6, 3), dtype=bool)
    for v, faces in enumerate([[0, 1, 2, 3], [0, 1, 4], [2, 3, 5]]):
        vis[faces, v] = True
    row = measure(sp.csr_matrix(vis), np.ones(6), np.linspace(0, 1, 6), 1.0, 10)
    assert (row["k_greedy"], row["k_prune"], row["k_ilp"]) == (3, 2, 2)
    assert row["gap_pct"] == pytest.approx(50) and row["gap_prune_pct"] == pytest.approx(0)
    assert row["skipped_share"] == row["unseen_share"] == 0
    assert exact_sign_flip_p(4) == 0.125 and exact_sign_flip_p(0) == 1.0
    assert holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
