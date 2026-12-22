"""Compare candidate filtering and coverage across voxel resolutions on one mesh."""
from __future__ import annotations

import argparse
import statistics
from pathlib import Path

import yaml

from .runner import run_grid


def run(mesh_name: str, seeds: int = 5, config_path: str = "configs/pipeline.yaml") -> list[dict]:
    cfg = yaml.safe_load(Path(config_path).read_text())
    mesh = next(item for item in cfg["meshes"] if item["name"] == mesh_name)
    pipeline = next(item for item in cfg["pipelines"]
                    if item["setcover"] == "greedy" and item["tsp"] == "2opt")
    cfg.update(seeds=list(range(seeds)), meshes=[mesh], pipelines=[pipeline], cache_dir=None)
    rows = []
    for res in (2.0, 1.0, 0.5):
        trial = {**cfg, "voxels": {**cfg["voxels"], "res": res}}
        result = run_grid(trial, log=lambda _: None)
        rows.append({
            "resolution_m": res,
            "effective_margin_m": trial["voxels"]["inflate"] + 3 ** 0.5 * res / 2,
            "target_met": sum(row["target_met"] for row in result),
            "n": len(result),
            "rejected_candidates_median": statistics.median(row["cnt_candidates_rejected"] for row in result),
            "coverage_total_median": statistics.median(row["coverage"] for row in result),
            "coverage_coverable_median": statistics.median(row["coverage_of_coverable"] for row in result),
        })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", help="mesh name from the pipeline config")
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--config", default="configs/pipeline.yaml")
    args = parser.parse_args()
    for row in run(args.mesh, args.seeds, args.config):
        print(row)


if __name__ == "__main__":
    main()
