"""Summary statistics and non-parametric tests for repeated runs."""
from __future__ import annotations

import math
import warnings
from itertools import combinations

import numpy as np
from scipy import stats as sps


def summarize(values) -> dict:
    """Median, quartiles, IQR, mean and the 95% t-interval of the mean."""
    x = np.asarray(values, dtype=float)
    n = len(x)
    if n == 0:
        raise ValueError("no values to summarize")
    q1, median, q3 = np.percentile(x, [25, 50, 75])
    mean = float(x.mean())
    half = float(sps.t.ppf(0.975, n - 1) * x.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    return {
        "n": n,
        "median": float(median),
        "q1": float(q1),
        "q3": float(q3),
        "iqr": float(q3 - q1),
        "mean": mean,
        "ci95_lo": mean - half,
        "ci95_hi": mean + half,
    }


def holm(pvalues) -> np.ndarray:
    """Holm step-down adjusted p-values (controls the family-wise error rate).

    Sort ascending; the i-th smallest (0-based) is multiplied by (m - i), then the
    running maximum keeps the adjusted values monotone. Capped at 1.
    """
    p = np.asarray(pvalues, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adjusted = np.maximum.accumulate((m - np.arange(m)) * p[order])
    out = np.empty(m)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def wilcoxon_signed_rank(a, b) -> tuple[float, float]:
    """Two-sided Wilcoxon signed-rank test on paired samples: (statistic, p).

    Returns p = 1 when every pair is tied, where the test is undefined.
    """
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise ValueError("paired samples must have the same length")
    if np.allclose(a, b):
        return 0.0, 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = sps.wilcoxon(a, b, zero_method="wilcox", alternative="two-sided")
    return float(result.statistic), float(result.pvalue)


def pairwise_wilcoxon(samples: dict, alpha: float = 0.05) -> list[dict]:
    """Every pair of methods compared on the same instances, Holm-corrected.

    ``samples`` maps a method name to its values, aligned so that index i of every
    method is the same instance (same mesh and seed).
    """
    rows = []
    for a, b in combinations(samples, 2):
        xa, xb = np.asarray(samples[a], dtype=float), np.asarray(samples[b], dtype=float)
        statistic, p = wilcoxon_signed_rank(xa, xb)
        rows.append(
            {
                "a": a,
                "b": b,
                "n": len(xa),
                "median_diff": float(np.median(xa - xb)),
                "statistic": statistic,
                "p": p,
            }
        )
    if rows:
        for row, adjusted in zip(rows, holm([r["p"] for r in rows])):
            row["p_holm"] = float(adjusted)
            row["significant"] = bool(adjusted < alpha)
    return rows
