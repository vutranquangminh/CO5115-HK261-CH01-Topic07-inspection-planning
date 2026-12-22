"""Summary statistics and non-parametric tests for repeated runs."""
from __future__ import annotations

import math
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
    d = a - b
    if d.ndim != 1 or not np.isfinite(d).all():
        raise ValueError("expected finite one-dimensional samples")
    d = d[d != 0]
    if not len(d):
        return 0.0, 1.0
    if len(d) > 100:
        result = sps.wilcoxon(d, method="asymptotic")
        return float(result.statistic), float(result.pvalue)
    # Twice the midranks are integers even with ties. Count sign assignments
    # by subset sum in O(n^3) time / O(n^2) space, using arbitrary precision.
    ranks = (2 * sps.rankdata(abs(d))).astype(int)
    tail = int(min(ranks[d > 0].sum(), ranks[d < 0].sum()))
    counts = [1] + [0] * tail
    for rank in ranks:
        for i in range(tail, rank - 1, -1):
            counts[i] += counts[i - rank]
    return tail / 2, min(1., 2 * sum(counts) / 2**len(d))


def pairwise_wilcoxon(samples: dict, alpha: float = 0.05) -> list[dict]:
    """Every pair of methods compared on the same instances, Holm-corrected.

    ``samples`` maps a method name to its values, aligned so that index i of every
    method is the same instance (same mesh and seed). Seed-keyed mappings
    use the intersection of keys for each comparison.
    """
    rows = []
    for a, b in combinations(samples, 2):
        left, right = samples[a], samples[b]
        if isinstance(left, dict):
            keys = sorted(left.keys() & right.keys())
            if not keys:
                continue
            left, right = [left[k] for k in keys], [right[k] for k in keys]
        xa, xb = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
        statistic, p = wilcoxon_signed_rank(xa, xb)
        rows.append(
            {
                "a": a,
                "b": b,
                "n": int(np.count_nonzero(xa != xb)),
                "n_pairs": len(xa),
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
