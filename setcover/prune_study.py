"""Prune, area vs count weights, and the skipped surface on the pipeline instances.

    python -m setcover.prune_study [--config configs/pipeline.yaml]

Uses the pipeline's prepare_instance, seeds and budget_seconds, at tau 0.95 and 1. Writes
results/tv2/prune.csv (one row per mesh, seed and tau) and prune_summary.csv (medians).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from setcover import SetCoverInstance, greedy_lazy, prune_redundant, solve_ilp
from setcover.study import write_csv

TAUS = (0.95, 1.0)


def exact_sign_flip_p(helped: int) -> float:
    """Two-sided exact Wilcoxon p when every nonzero difference has the same sign (prune never adds)."""
    return min(1.0, 2.0 / 2 ** helped)


def holm(pvalues) -> list[float]:
    """Holm-adjusted p-values, in the input order."""
    p = np.asarray(pvalues, dtype=float)
    adjusted, running = np.empty_like(p), 0.0
    for rank, i in enumerate(np.argsort(p)):
        running = max(running, min(1.0, (len(p) - rank) * p[i]))
        adjusted[i] = running
    return adjusted.tolist()


def measure(vis, areas, heights, tau: float, time_limit: float) -> dict:
    """vis is (|F|, |V|); heights holds the face centroids' height as a fraction of the mesh height."""
    inst = SetCoverInstance(vis.T.tocsr(), areas)
    greedy = greedy_lazy(inst, tau)
    kept, _ = prune_redundant(inst, greedy.selected, tau)
    ilp = solve_ilp(inst, tau, time_limit=time_limit)
    seen = inst.coverable()
    skipped = seen & ~inst.covered_mask(greedy.selected)
    area, total, low = inst.area, inst.area.sum(), np.asarray(heights) < 0.1
    nan = float("nan")
    certified = ilp.status == "optimal"  # an uncertified incumbent is not reported as OPT
    row = dict(tau=tau, k_greedy=greedy.k, k_prune=len(kept), ilp_status=ilp.status,
               k_ilp=ilp.objective if certified else nan,
               ilp_s=ilp.runtime_s, k_count=greedy_lazy(inst, tau, weights="count").k if tau == 1.0 else nan,
               unseen_share=area[~seen].sum() / total, skipped_share=area[skipped].sum() / total,
               low_share=area[low].sum() / total,
               skipped_low_share=area[skipped & low].sum() / area[skipped].sum() if skipped.any() else nan)
    row["gap_pct"] = 100 * (greedy.k / ilp.objective - 1) if certified else nan
    row["gap_prune_pct"] = 100 * (len(kept) / ilp.objective - 1) if certified else nan
    return row


def summarize(rows: list[dict]) -> list[dict]:
    keys = list(dict.fromkeys((r["mesh"], r["tau"]) for r in rows))
    out = []
    for mesh, tau in keys:
        group = [r for r in rows if (r["mesh"], r["tau"]) == (mesh, tau)]
        row = dict(mesh=mesh, tau=tau, n=len(group), n_certified=sum(r["ilp_status"] == "optimal" for r in group),
                   prune_helped=sum(r["k_prune"] < r["k_greedy"] for r in group))
        for name in ("k_greedy", "k_prune", "k_ilp", "k_count", "gap_pct", "gap_prune_pct", "unseen_share",
                     "skipped_share", "low_share", "skipped_low_share"):
            values = np.array([r[name] for r in group], dtype=float)
            row[name] = float(np.nanmedian(values)) if np.isfinite(values).any() else float("nan")
        out.append(row)
    for row, p in zip(out, holm([exact_sign_flip_p(r["prune_helped"]) for r in out])):
        row["p_prune_holm"] = p
    return out


def main() -> None:
    import yaml

    from experiments.runner import default_stages, prepare_instance

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default="configs/pipeline.yaml")
    cfg = yaml.safe_load(Path(parser.parse_args().config).read_text())
    seeds = range(cfg["seeds"]) if isinstance(cfg["seeds"], int) else cfg["seeds"]
    stages, rows = default_stages(), []
    for mesh_cfg in cfg["meshes"]:
        for seed in seeds:
            instance = prepare_instance(mesh_cfg, seed, cfg, stages)
            z = instance.mesh.vertices[instance.mesh.faces][:, :, 2].mean(axis=1)
            low, high = instance.mesh.vertices[:, 2].min(), instance.mesh.vertices[:, 2].max()
            for tau in TAUS:
                rows.append(dict(mesh=mesh_cfg["name"], seed=seed, **measure(
                    instance.vis, instance.areas, (z - low) / (high - low), tau, cfg["budget_seconds"])))
        print(mesh_cfg["name"], "done", flush=True)
    out = Path("results/tv2")
    out.mkdir(parents=True, exist_ok=True)
    summary = summarize(rows)
    write_csv(rows, out / "prune.csv")
    write_csv(summary, out / "prune_summary.csv")
    for row in summary:
        print({k: round(v, 5) if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
