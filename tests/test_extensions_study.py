"""Unit tests of the TV5 study statistics helpers and the study config rules."""
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from extensions.study import holm, summarize, wilcoxon

CONFIG = Path(__file__).resolve().parent.parent / "configs" / "tv5_study.json"


def test_holm_hand_computed():
    # sorted 0.01, 0.03, 0.04, 0.5 -> x4, x3, x2, x1 = 0.04, 0.09, 0.08 -> max 0.09, 0.5
    assert holm([0.01, 0.04, 0.03, 0.5]) == pytest.approx([0.04, 0.09, 0.09, 0.5])


def test_holm_single_p_unchanged():
    assert holm([0.03]) == pytest.approx([0.03])


def test_holm_monotone_capped_and_not_below_raw():
    rng = np.random.default_rng(0)
    ps = rng.uniform(0, 1, 20) ** 3
    adj = np.asarray(holm(ps))
    assert (adj <= 1.0).all() and (adj >= ps - 1e-12).all()
    assert (np.diff(adj[np.argsort(ps)]) >= -1e-12).all()
    assert holm([0.6, 0.7, 0.9]) == pytest.approx([1.0, 1.0, 1.0])


def test_wilcoxon_all_zero_differences():
    a = [1.0, 2.0, 3.0, 4.0]
    assert wilcoxon(a, a)[1] == 1.0


def test_wilcoxon_clear_shift():
    a = np.arange(1.0, 21.0)
    assert wilcoxon(a + 5.0 + 0.01 * a, a)[1] < 0.05


def test_wilcoxon_matches_scipy():
    rng = np.random.default_rng(1)
    a, b = rng.normal(0.3, 1, 25), rng.normal(0, 1, 25)
    st, p = wilcoxon(a, b)
    ref = stats.wilcoxon(a, b, alternative="two-sided")
    assert p == pytest.approx(ref.pvalue)
    assert st == pytest.approx(ref.statistic)


def test_summarize_hand_computed():
    s = summarize([1, 2, 3, 4, 10])
    assert (s["n"], s["median"], s["q1"], s["q3"], s["iqr"], s["mean"]) == (5, 3.0, 2.0, 4.0, 2.0, 4.0)
    assert s["ci95"] == pytest.approx(stats.t.ppf(0.975, 4) * math.sqrt(12.5) / math.sqrt(5))
    assert s["ci95"] == pytest.approx(4.3903, abs=1e-3)
    assert (s["min"], s["max"]) == (1.0, 10.0)


def test_config_seed_rules():
    cfg = json.loads(CONFIG.read_text())
    assert cfg["report_seeds"] >= 30
    assert cfg["robustness"]["seeds"] >= 30
    assert not set(cfg["tuning_seeds"]) & set(range(cfg["report_seeds"]))
