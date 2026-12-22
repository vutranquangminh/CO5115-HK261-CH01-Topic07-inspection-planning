"""Paired TV2 benchmark on real geometry. Run with python -m setcover.real_study.

Times are diagnostic, not comparable: greedy is unbounded, ILP and LP each
have their own time_limit. The question is the quality gap to a reference.
"""
import argparse
import csv
import json
import hashlib
from time import perf_counter
from pathlib import Path

import numpy as np

from geometry import generate_candidates, load_mesh, visibility_matrix
from . import SetCoverInstance, set_cover, solve_ilp, solve_lp


def measure(vis, areas, tau, limit):
    """One greedy run and two reference solves on the same faces and candidates."""
    inst = SetCoverInstance(vis.T, areas)
    counts = {}
    start = perf_counter()
    chosen = set_cover(vis, areas, tau, "lazy", counts)
    greedy_s = perf_counter() - start
    exact = solve_ilp(inst, tau, time_limit=limit)
    lp = solve_lp(inst, tau, time_limit=limit)
    certified = exact.status == "optimal"
    gap = (len(chosen) / exact.objective - 1) * 100 if certified else None
    ilp_global = inst.covered_area(exact.selected) / inst.area.sum() if exact.selected else None
    return dict(tau=tau, **counts, greedy_s=greedy_s, ilp_s=exact.runtime_s, lp_s=lp.runtime_s,
                ilp_global=ilp_global, ilp_status=exact.status, k_ilp=exact.objective,
                ilp_bound=exact.bound, lp_status=lp.status, lp_bound=lp.bound, gap_pct=gap)


def summarize_rows(rows, cfg):
    """Preserve all observations and count certification separately for ILP and LP.

    Exact gaps describe certified pairs only; no paired inference against OPT,
    since the difference is nonnegative by construction. Empty subsets are blank.
    """
    summary = []
    complete = True
    for name in cfg["meshes"]:
        for tau in cfg["taus"]:
            group = [r for r in rows if r["mesh"] == name and float(r["tau"]) == tau]
            pairs = [r for r in group if r["ilp_status"] == "optimal"
                     and r["gap_pct"] not in ("", None) and np.isfinite(float(r["gap_pct"]))]
            lp_pairs = [r for r in group if r["lp_status"] == "optimal"
                        and np.isfinite(float(r["lp_bound"]))]
            seeds = list(range(cfg["seeds"])) if isinstance(cfg["seeds"], int) else list(cfg["seeds"])
            expected = len(seeds)
            valid_seeds = (len(set(seeds)) == expected
                           and sorted(int(r["seed"]) for r in group) == sorted(seeds))
            certified = valid_seeds and expected >= 30 and len(pairs) == expected
            complete &= certified
            if any(float(r["gap_pct"]) < -1e-8 for r in pairs):
                complete = False
                certified = False
            stats = dict(mesh=name, tau=tau, n_expected=expected, n_total=len(group),
                         n_certified=len(pairs), n_lp_certified=len(lp_pairs),
                         ilp_certification_rate=len(pairs) / len(group) if group else None,
                         lp_certification_rate=len(lp_pairs) / len(group) if group else None,
                         complete_ilp_pairs=certified,
                         ties=sum(float(r["gap_pct"]) == 0 for r in pairs),
                         n_eff=sum(float(r["gap_pct"]) != 0 for r in pairs),
                         possible=sum(str(r["global_target_feasible"]) == "True" for r in group),
                         met=sum(str(r["global_target_met"]) == "True" for r in group))
            for key in ("coverable_fraction", "covered_fraction_of_coverable", "coverage_global",
                        "ilp_global", "k", "k_ilp", "lp_bound", "gap_pct"):
                source = lp_pairs if key == "lp_bound" else pairs if key in (
                    "ilp_global", "k_ilp", "gap_pct") else group
                values = [float(r[key]) for r in source if r[key] not in ("", None)
                          and np.isfinite(float(r[key]))]
                if values:
                    q1, median, q3 = np.percentile(values, [25, 50, 75])
                    stats[key] = f"{median:.4f} [{q1:.4f}, {q3:.4f}]"
                else:
                    stats[key] = ""
            summary.append(stats)
    return summary, complete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-config", type=Path,
                        help="Use the pipeline's prepare_instance and its seeds, tau and budget.")
    args = parser.parse_args()
    if args.pipeline_config:
        import yaml
        from experiments.runner import default_stages, prepare_instance

        pipeline = yaml.safe_load(args.pipeline_config.read_text())
        cfg = dict(meshes=[m["name"] for m in pipeline["meshes"]], seeds=pipeline["seeds"],
                   taus=[pipeline["tau"]], time_limit=pipeline["budget_seconds"])
        stages = default_stages()
        mesh_cfg = {m["name"]: m for m in pipeline["meshes"]}
        out = Path("results/tv2/pipeline.csv")
    else:
        pipeline = None
        cfg = json.loads(Path("configs/setcover_real.json").read_text())
        out = Path("results/tv2/real.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    summary_path = out.with_name(out.stem + "_summary.csv")
    # Do not leave a stale summary looking like a fresh, interrupted run.
    summary_path.unlink(missing_ok=True)
    root = Path(__file__).resolve().parent.parent
    sources = list((root / "geometry").glob("*.py"))
    if pipeline is not None:
        sources.append(root / "experiments/runner.py")
    hashes = {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest()
              for path in sorted(sources)}
    out.with_name(out.stem + "_manifest.json").write_text(json.dumps(
        {"config": cfg, "pipeline_config": pipeline, "source_sha256": hashes}, indent=2) + "\n")
    seeds = range(cfg["seeds"]) if isinstance(cfg["seeds"], int) else cfg["seeds"]
    with out.open("w", newline="") as stream:
        writer = None
        for name in cfg["meshes"]:
            if pipeline is None:
                mesh = load_mesh(f"data/meshes/{name}.stl")
            for seed in seeds:
                if pipeline is not None:
                    instance = prepare_instance(mesh_cfg[name], seed, pipeline, stages)
                    vis, areas = instance.vis, instance.areas
                else:
                    candidates = generate_candidates(mesh, cfg["candidates"], seed, cfg["mode"],
                                                     cam=cfg["camera"])
                    vis, areas = visibility_matrix(mesh, candidates, cfg["camera"]), mesh.areas
                for tau in cfg["taus"]:
                    row = dict(mesh=name, seed=seed, **measure(vis, areas, tau, cfg["time_limit"]))
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
                stream.flush()
    with out.open() as stream:
        rows = list(csv.DictReader(stream))
    summary, complete = summarize_rows(rows, cfg)
    with summary_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    if not complete:
        raise RuntimeError("Incomplete or inconsistent paired study. Inspect the raw and summary CSVs.")


if __name__ == "__main__":
    main()
