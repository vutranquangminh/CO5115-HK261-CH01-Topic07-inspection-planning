import csv
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from experiments.runner import (
    coverage,
    default_stages,
    evaluate,
    exclusion_rows,
    prepare_instance,
    run_config,
    run_grid,
    significance_rows,
    summarize_rows,
    tour_length,
)
from experiments.scaling import fit_loglog, plot_loglog
from experiments.stats import holm, pairwise_wilcoxon, summarize, wilcoxon_signed_rank
from tests.stub_stages import STAGES

CFG = {
    "seeds": 6,
    "tau": 0.9,
    "candidates": {"n": 40, "mode": "uniform"},
    "camera": {"d_max": 8.0},
    "voxels": {"res": 0.5, "inflate": 0.3},
    "meshes": [{"name": "box", "path": "box", "target_faces": 200}],
    "pipelines": [
        {"name": "greedy+identity", "setcover": "greedy", "tsp": "identity"},
        {"name": "greedy+nn", "setcover": "greedy", "tsp": "nn"},
    ],
}


# ---------------------------------------------------------------- stats

def test_summarize():
    s = summarize([1, 2, 3, 4, 5])
    assert s["n"] == 5 and s["median"] == 3 and s["iqr"] == 2 and s["mean"] == 3
    # t(0.975, 4) = 2.776, sd = 1.5811 -> half width 1.963
    assert s["ci95_hi"] - s["mean"] == pytest.approx(1.963, abs=1e-3)
    assert np.isnan(summarize([7.0])["ci95_lo"])


def test_holm_matches_hand_computation():
    # Sorted: 0.01 * 4, 0.02 * 3, 0.03 * 2, 0.04 * 1, then the running maximum.
    assert holm([0.04, 0.01, 0.03, 0.02]) == pytest.approx([0.06, 0.04, 0.06, 0.06])
    assert holm([0.5, 0.9]) == pytest.approx([1.0, 1.0])


def test_wilcoxon():
    rng = np.random.default_rng(0)
    a = rng.normal(10.0, 1.0, 30)
    assert wilcoxon_signed_rank(a, a + 2.0 + rng.normal(0, 0.1, 30))[1] < 1e-5
    assert wilcoxon_signed_rank(a, a) == (0.0, 1.0)
    with pytest.raises(ValueError):
        wilcoxon_signed_rank([1, 2], [1, 2, 3])


def test_pairwise_wilcoxon_applies_holm():
    rng = np.random.default_rng(1)
    base = rng.normal(100.0, 5.0, 30)
    rows = pairwise_wilcoxon({"A": base, "B": base - 10.0 + rng.normal(0, 1, 30), "C": base + rng.normal(0, 1, 30)})
    by_pair = {(r["a"], r["b"]): r for r in rows}
    assert len(rows) == 3
    assert by_pair[("A", "B")]["significant"] and by_pair[("A", "B")]["median_diff"] > 0
    assert not by_pair[("A", "C")]["significant"]
    assert all(r["p_holm"] >= r["p"] for r in rows)


# ---------------------------------------------------------------- scaling

def test_fit_loglog_recovers_the_exponent(tmp_path):
    n = np.array([100, 200, 400, 800, 1600])
    fit = fit_loglog(n, 3e-6 * n**2)
    assert fit["slope"] == pytest.approx(2.0) and fit["r2"] == pytest.approx(1.0)
    fits = plot_loglog({"quadratic": (n, 3e-6 * n**2), "linear": (n, 1e-4 * n)}, tmp_path / "s.png",
                       xlabel="n", ylabel="t", title="t", reference={"O(n)": 1.0})
    assert fits["linear"]["slope"] == pytest.approx(1.0)
    assert (tmp_path / "s.png").stat().st_size > 0


# ---------------------------------------------------------------- runner

def test_coverage_is_area_weighted():
    vis = csr_matrix(np.array([[1, 0], [0, 1], [0, 0]]))
    areas = np.array([1.0, 2.0, 1.0])
    assert coverage(vis, areas, [0]) == pytest.approx(0.25)
    assert coverage(vis, areas, [0, 1]) == pytest.approx(0.75)
    assert coverage(vis, areas, []) == 0.0


def test_tour_length_is_closed_and_validated():
    D = np.array([[0, 1, 4], [1, 0, 2], [4, 2, 0]], dtype=float)
    assert tour_length(D, [0, 1, 2]) == 7.0
    assert tour_length(D, [0, 1, 2, 0]) == 7.0
    with pytest.raises(ValueError):
        tour_length(D, [0, 1, 1])


def test_evaluate_returns_the_agreed_fields():
    instance = prepare_instance(CFG["meshes"][0], 0, CFG, STAGES)
    result = evaluate(instance, "greedy", "nn", CFG["tau"], STAGES)
    assert set(result) == {"coverage", "overlap", "n_viewpoints", "tour_length", "time_per_phase", "peak_mem", "counters"}
    coverable = coverage(instance.vis, instance.areas, range(len(instance.cands)))
    assert 0 < coverable < CFG["tau"]  # the underside is unreachable from above ground
    assert CFG["tau"] <= result["coverage"] / coverable <= 1
    assert result["n_viewpoints"] >= 2 and result["tour_length"] > 0
    assert set(result["time_per_phase"]) == {"load", "candidates", "visibility", "voxels", "setcover", "distance", "tsp"}
    assert result["counters"]["distance"]["los_checks"] > 0  # routing counters are collected
    assert result["counters"]["setcover"]["iterations"] == result["n_viewpoints"]


def test_run_grid_is_reproducible_and_shares_the_distance_matrix():
    rows = run_grid(CFG, STAGES, log=lambda _: None)
    again = run_grid(CFG, STAGES, log=lambda _: None)
    assert len(rows) == 6 * 2
    keys = ("mesh", "seed", "pipeline", "coverage", "n_viewpoints", "tour_length")
    assert [[r[k] for k in keys] for r in rows] == [[r[k] for k in keys] for r in again]
    for a, b in zip(rows[0::2], rows[1::2]):  # same seed, two tour solvers
        assert a["n_viewpoints"] == b["n_viewpoints"] and a["time_distance"] == b["time_distance"]

    summary = summarize_rows(rows)
    assert {s["metric"] for s in summary} == {
        "coverage", "coverage_of_coverable", "overlap", "n_viewpoints", "tour_length", "time_total"
    }
    assert all(s["n"] == 6 for s in summary)
    tests = significance_rows(rows)
    assert {t["metric"] for t in tests} == {"n_viewpoints", "tour_length"}
    same_cover = next(t for t in tests if t["metric"] == "n_viewpoints")
    assert same_cover["p"] == 1.0  # both pipelines share the set cover


def test_memory_is_measured_when_asked():
    rows = run_grid({**CFG, "seeds": 1, "measure_memory": True}, STAGES, log=lambda _: None)
    assert all(r["peak_mem_mb"] > 0 for r in rows)
    assert all(r["peak_mem_mb"] == 0 for r in run_grid({**CFG, "seeds": 1}, STAGES, log=lambda _: None))


def test_run_config_writes_tables(tmp_path):
    import yaml

    cfg = {**CFG, "seeds": [3, 4], "out": str(tmp_path / "out")}
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    out = run_config(str(path), "tests.stub_stages:STAGES")
    runs = list(csv.DictReader(open(out / "runs.csv")))
    assert len(runs) == 4 and {r["seed"] for r in runs} == {"3", "4"}
    assert (out / "summary.csv").exists() and (out / "tests.csv").exists()
    assert next(csv.reader(open(out / "exclusions.csv"))) == ["mesh", "pipeline", "seed", "reason"]
    assert json.loads((out / "env.json").read_text())["config"]["tau"] == 0.9


def test_exact_signed_rank_with_zeros_and_small_differences():
    x = np.r_[np.ones(5), np.zeros(25)]
    row, = pairwise_wilcoxon({"a": x, "b": np.zeros(30)})
    assert row["n"] == 5 and row["n_pairs"] == 30
    assert row["p"] == 0.0625
    assert wilcoxon_signed_rank(np.full(30, 1000.), np.full(30, 1000.005))[1] == 2**-29


def test_pairing_on_shared_seed_only():
    rows = [dict(mesh="m", pipeline=p, seed=s, tour_length=x, n_viewpoints=x)
            for p, s, x in [("A", 0, 1), ("A", 1, 7), ("B", 1, 5), ("B", 2, 9)]]
    assert all(t["n_pairs"] == 1 and t["median_diff"] == 2 for t in significance_rows(rows))
    with pytest.raises(ValueError, match="duplicate"):
        significance_rows(rows + rows[:1])


def test_summaries_use_the_same_successful_seeds_for_every_pipeline():
    rows = [
        dict(mesh="m", pipeline="A", seed=0, coverage=0.5, coverage_of_coverable=0.9,
             n_viewpoints=2, tour_length=10, time_total=1),
        dict(mesh="m", pipeline="A", seed=1, coverage=0.6, coverage_of_coverable=0.91,
             n_viewpoints=3, tour_length=9, time_total=2),
        dict(mesh="m", pipeline="B", seed=1, coverage=0.7, coverage_of_coverable=0.92,
             n_viewpoints=4, tour_length=8, time_total=3),
        dict(mesh="m", pipeline="B", seed=2, coverage=0.8, coverage_of_coverable=0.93,
             n_viewpoints=5, tour_length=7, time_total=4),
    ]
    summaries = summarize_rows(rows)
    assert len(summaries) == 10
    assert {row["n"] for row in summaries} == {1}
    assert {row["pipeline"] for row in summaries} == {"A", "B"}


def test_exclusion_rows_records_failure_and_target_miss():
    rows = [
        dict(mesh="m", pipeline="A", seed=0, status="ok", target_met=True),
        dict(mesh="m", pipeline="A", seed=1, status="failed", error="timeout"),
        dict(mesh="m", pipeline="B", seed=2, status="ok", target_met=False),
    ]
    assert exclusion_rows(rows) == [
        dict(mesh="m", pipeline="A", seed=1, reason="timeout"),
        dict(mesh="m", pipeline="B", seed=2, reason="below_target"),
    ]


def test_solver_options_and_failure_isolation():
    calls = []

    def solve(D, method, **kw):
        calls.append(kw)
        if method == "lkh":
            raise FileNotFoundError("missing LKH")
        return list(range(len(D)))

    pipelines = [dict(name="a", setcover="greedy", tsp="lkh", tsp_options={"runs": 2}),
                 CFG["pipelines"][0]]
    failed, ok = run_grid(dict(CFG, seeds=[4], pipelines=pipelines, budget_seconds=10),
                          dict(STAGES, solve_tour=solve))
    assert calls[0]["seed"] == 5 and calls[0]["time_limit"] == 10 and calls[0]["runs"] == 2
    assert failed["status"] == "failed" and ok["status"] == "ok"
    assert all(s["pipeline"] == ok["pipeline"] for s in summarize_rows([failed, ok]))


def test_real_pipeline_filters_and_caches(tmp_path):
    import yaml
    from pathlib import Path
    from experiments.runner import _run_cache_dir

    cfg = yaml.safe_load(Path("configs/pipeline.yaml").read_text())
    cfg.update(seeds=1, meshes=cfg["meshes"][:1], pipelines=cfg["pipelines"][:1], cache_dir=tmp_path)
    row, = run_grid(cfg)
    assert row["status"] == "ok" and row["target_met"]
    assert row["cnt_distance_n_snapped"] == 0
    assert row["coverage"] <= row["coverage_of_coverable"] <= 1 + 1e-10
    run_dir = _run_cache_dir(cfg)
    path = run_dir / row["pipeline"] / "D_hoa_hakanaia_0.npy"
    idx = np.load(path.with_suffix(".indices.npy"))
    assert np.load(path).shape == (len(idx), len(idx))
    with np.load(run_dir / "Vis_hoa_hakanaia_0.npz") as vis:
        assert len(vis["cands"]) + row["cnt_candidates_rejected"] == cfg["candidates"]["n"]
        assert max(idx) < len(vis["cands"])
    other = {**cfg, "voxels": {**cfg["voxels"], "res": 1.0}}
    assert _run_cache_dir(other) != run_dir


def test_budget_and_set_cover_options():
    options = {}

    def cover(vis, areas, tau, method, seed, time_limit, **kw):
        options.update(seed=seed, time_limit=time_limit, **kw)
        return STAGES["set_cover"](vis, areas, tau, method)

    pipeline = dict(name="a", setcover="ilp", tsp="nn", setcover_options={"prune": True})
    row, = run_grid(dict(CFG, seeds=[3], pipelines=[pipeline], budget_seconds=5),
                    dict(STAGES, set_cover=cover))
    assert row["status"] == "ok"
    assert options == {"seed": 3, "time_limit": 5, "prune": True}


def test_unmet_coverable_target_is_excluded():
    def incomplete(vis, areas, tau, method):
        return [0]

    rows = run_grid(dict(CFG, seeds=1), dict(STAGES, set_cover=incomplete))
    assert all(row["status"] == "ok" and not row["target_met"] for row in rows)
    assert not summarize_rows(rows) and not significance_rows(rows)


def test_density_sizes_candidates_from_the_surface_and_all_of_them_are_free(tmp_path):
    import yaml
    from pathlib import Path
    from geometry import candidate_count, load_mesh

    cfg = yaml.safe_load(Path("configs/pipeline.yaml").read_text())
    cfg.update(seeds=1, meshes=cfg["meshes"][:1], cache_dir=tmp_path)
    cfg["candidates"] = {"density": 0.5, "n": 20, "mode": "normal"}
    mesh_cfg = cfg["meshes"][0]
    expected = candidate_count(load_mesh(mesh_cfg["path"]), 0.5, floor=20)
    instance = prepare_instance(mesh_cfg, 0, cfg, default_stages())
    assert expected > 20
    assert len(instance.cands) == expected                      # none filtered away afterwards
    assert instance.counters["candidates"]["rejected"] == 0
    assert instance.counters["candidates"]["rejected_infeasible"] > 0   # the sampler did the rejecting


def test_parallel_workers_give_the_same_rows_as_a_serial_run():
    timeless = lambda rows: [{k: v for k, v in r.items() if not k.startswith("time")} for r in rows]
    serial = run_grid(CFG, STAGES, log=lambda _: None)
    assert timeless(run_grid(CFG, STAGES, log=lambda _: None, workers=2)) == timeless(serial)


def test_collect_copies_tables_only_and_drops_local_paths(tmp_path):
    from experiments.collect import collect

    study = tmp_path / "results" / "tv5"
    (study / "viz").mkdir(parents=True)
    (study / "profile.txt").write_text(f"{tmp_path}/extensions/aco.py:10\n")
    (study / "fig.png").write_bytes(b"png")
    (study / "viz" / "data.json").write_text("{}")
    out = tmp_path / "report" / "data"
    written = collect(tmp_path / "results", out, root=tmp_path)
    assert written == [out / "tv5" / "profile.txt"]
    assert written[0].read_text() == "extensions/aco.py:10\n"
