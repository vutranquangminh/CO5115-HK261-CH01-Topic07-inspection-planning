"""Log-log scaling: fit the empirical exponent and plot it against theory.

Run ``python -m experiments.scaling --out results/scaling`` for the routing benchmark.
"""
from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path

import numpy as np

SERIES_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SERIES_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
INK, INK_SECONDARY, GRID = "#191919", "#666666", "#e5e5e5"


def fit_loglog(x, y) -> dict:
    """Least-squares line through (log x, log y): y ~ c * x^slope."""
    lx, ly = np.log(np.asarray(x, dtype=float)), np.log(np.asarray(y, dtype=float))
    slope, intercept = np.polyfit(lx, ly, 1)
    residual = ly - (slope * lx + intercept)
    total = ly - ly.mean()
    r2 = 1.0 - float(residual @ residual) / float(total @ total) if float(total @ total) > 0 else 1.0
    return {"slope": float(slope), "intercept": float(intercept), "r2": r2}


def plot_loglog(series: dict, path, *, xlabel: str, ylabel: str, title: str, reference: dict | None = None):
    """Plot each ``label -> (x, y)`` on log-log axes with its fitted exponent.

    ``reference`` maps a label such as ``"O(N)"`` to a slope; each is drawn as a dashed
    guide through the first point of the first series.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(series) > len(SERIES_COLORS):
        raise ValueError(f"at most {len(SERIES_COLORS)} series per chart")
    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=160)
    fits = {}
    for (label, (x, y)), color, marker in zip(series.items(), SERIES_COLORS, SERIES_MARKERS):
        fit = fits[label] = fit_loglog(x, y)
        ax.plot(x, y, color=color, marker=marker, markersize=7, linewidth=2,
                markeredgecolor="white", markeredgewidth=1.2,
                label=f"{label} (slope {fit['slope']:.2f})")
    if reference:
        x0, y0 = next(iter(series.values()))
        xs = np.array([min(x0), max(x0)], dtype=float)
        for label, slope in reference.items():
            ax.plot(xs, y0[0] * (xs / xs[0]) ** slope, color=INK_SECONDARY, linestyle="--",
                    linewidth=1, label=label)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(xlabel, color=INK_SECONDARY)
    ax.set_ylabel(ylabel, color=INK_SECONDARY)
    ax.set_title(title, color=INK, loc="left", fontsize=11)
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.tick_params(colors=INK_SECONDARY, which="both")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.legend(frameon=False, labelcolor=INK, fontsize=9)
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    return fits


def routing_scaling(resolutions=(2.0, 1.0, 0.5, 0.4, 0.25), k: int = 12, seed: int = 0, repeats: int = 3) -> list[dict]:
    """Time and node counts of the grid searches as the grid is refined.

    Uses the exact grid mode (``smooth=False``) so every pair is searched and the counts
    depend only on the grid, not on sight shortcuts. Reports the median of ``repeats``.
    """
    from routing import VoxelGrid, distance_matrix
    rng = np.random.default_rng(seed)
    directions = rng.normal(size=(k, 3))
    points = 9.0 * directions / np.linalg.norm(directions, axis=1, keepdims=True)
    rows = []
    for res in resolutions:
        # Keep the same 20 m domain and 8 m cube at every resolution.
        axis = -10 + (np.arange(round(20 / res)) + 0.5) * res
        inside = np.abs(axis) < 4
        blocked = inside[:, None, None] & inside[None, :, None] & inside[None, None, :]
        grid = VoxelGrid(np.full(3, -10.), res, blocked)
        for method in ("dijkstra", "astar"):
            times, counters = [], {}
            for _ in range(repeats):
                counters = {}
                start = time.perf_counter()
                distance_matrix(points, grid, method=method, smooth=False, counters=counters)
                times.append(time.perf_counter() - start)
            rows.append(
                {
                    "method": method,
                    "res": res,
                    "n_free": int(grid.blocked.size - grid.blocked.sum()),
                    "k": k,
                    "time_s": float(np.median(times)),
                    "nodes_expanded": counters["nodes_expanded"],
                    "heap_pops": counters["heap_pops"],
                }
            )
    return rows


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description="Routing scaling benchmark (log-log).")
    parser.add_argument("--out", default="results/scaling")
    parser.add_argument("--k", type=int, default=12)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = routing_scaling(k=args.k, seed=args.seed)
    with open(out / "routing_scaling.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    def series(column: str) -> dict:
        return {
            method: (
                [r["n_free"] for r in rows if r["method"] == method],
                [r[column] for r in rows if r["method"] == method],
            )
            for method in ("dijkstra", "astar")
        }

    for column, ylabel, name in (
        ("time_s", "time for all pairs (s)", "routing_time.png"),
        ("nodes_expanded", "nodes expanded for all pairs", "routing_nodes.png"),
    ):
        fits = plot_loglog(
            series(column), out / name,
            xlabel="free cells N", ylabel=ylabel,
            title=f"Grid search scaling, k = {args.k} points", reference={"O(N) guide": 1.0},
        )
        for method, fit in fits.items():
            print(f"{column:15s} {method:9s} slope={fit['slope']:.2f} r2={fit['r2']:.3f}")


if __name__ == "__main__":
    main()
