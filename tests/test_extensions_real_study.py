"""Smoke test of the TV5 real-mesh study on a tiny configuration, and of its effect size."""
import json
import os
from pathlib import Path

import numpy as np
import pytest
import yaml

from extensions.real_study import METHODS, active, largest_component, rank_biserial, run

CONFIG = Path(__file__).resolve().parent.parent / "configs" / "tv5_real_study.json"


def test_rank_biserial_known_values():
    assert rank_biserial([1, 2, 3], [2, 4, 6]) == -1.0
    assert rank_biserial([1, 1], [1, 1]) == 0.0
    assert rank_biserial([1, 0], [0, 2]) == pytest.approx(-1 / 3)  # ranks 1 (positive) and 2 (negative)


def test_unreachable_candidates_are_dropped():
    D = np.array([[0, np.inf, 1, 2], [np.inf, 0, np.inf, np.inf], [1, np.inf, 0, 1], [2, np.inf, 1, 0]])
    assert largest_component(D).tolist() == [0, 2, 3]


def test_tuning_mesh_is_not_a_report_mesh():
    cfg = json.loads(CONFIG.read_text())
    assert cfg["tuning"]["mesh"]["path"] not in [m["path"] for m in cfg["report_meshes"]]
    assert cfg["report_seeds"] >= 30 and cfg["solver_seeds"] >= 30


def test_run_writes_tables_and_no_method_beats_the_exact_optimum(tmp_path):
    cfg = json.loads(CONFIG.read_text())
    cfg.update(out=str(tmp_path / "out"), figures=str(tmp_path / "fig"), report_seeds=2, solver_seeds=2,
               convergence_iters=[1, 2], report_meshes=cfg["report_meshes"][:1])
    cfg["candidates"]["n"] = 30
    cfg["tuning"]["seeds"] = [100, 101]
    cfg["aco"].update(n_ants=3, n_iter=2)
    cfg["grid"] = {"lam": [0.0, 1.0], "beta": [2.0], "rho": [0.1], "alpha": [1.0]}
    cfg["gap"]["n"] = 8
    cfg["scaling"].update(n=[20, 40], repeats=1)
    cfg["similar_time_iters"] = 1
    if not os.environ.get("LKH_BIN"):
        del cfg["lkh"]
    res = run(cfg, workers=2)
    methods = active(METHODS, cfg)
    assert len(res["main"]) == 2 * len(methods)
    assert all(r["coverage"] >= cfg["tau"] * r["coverable"] - 1e-6 for r in res["main"])
    assert all(r["length"] >= r["joint"] - 1e-6 for r in res["gap"])
    for name in ("summary.md", "main.csv", "tests.csv", "real_convergence.png"):
        assert (tmp_path / "out" / name).is_file()


def test_density_study_uses_the_team_candidates_and_the_tuned_parameters():
    root = CONFIG.parent
    cfg, team = json.loads((root / "tv5_density_study.json").read_text()), yaml.safe_load((root / "pipeline.yaml").read_text())
    for key in ("tau", "candidates", "camera", "voxels"):
        assert cfg[key] == team[key]
    assert cfg["report_seeds"] >= 30 and "stages" in cfg


def test_run_with_given_parameters_only_compares(tmp_path):
    cfg = json.loads((CONFIG.parent / "tv5_density_study.json").read_text())
    cfg.update(out=str(tmp_path / "out"), figures=str(tmp_path / "fig"), report_seeds=2,
               candidates={"density": 0.03, "n": 20, "mode": "normal"}, report_meshes=cfg["report_meshes"][:1])
    cfg["chosen"]["aco"].update(n_ants=2, n_iter=2)
    del cfg["lkh"]
    res = run(cfg, workers=2)
    assert res["main"][0]["V"] > 20  # the density rule sets the size, n is only the minimum
    assert (tmp_path / "out" / "tests.csv").is_file() and not (tmp_path / "out" / "gap.csv").exists()
