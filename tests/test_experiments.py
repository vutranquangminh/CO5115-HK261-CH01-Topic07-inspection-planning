import csv
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from experiments.runner import (
    coverage,
    evaluate,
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
    assert set(result) == {"coverage", "n_viewpoints", "tour_length", "time_per_phase", "peak_mem", "counters"}
    assert result["coverage"] >= CFG["tau"]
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
    assert {s["metric"] for s in summary} == {"coverage", "n_viewpoints", "tour_length", "time_total"}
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
    assert json.loads((out / "env.json").read_text())["config"]["tau"] == 0.9
