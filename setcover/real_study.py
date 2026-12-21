"""Paired TV2 benchmark on the team's real geometry. Run with python -m setcover.real_study."""
import csv
import json
from time import perf_counter
from pathlib import Path

import numpy as np

from experiments.stats import holm, wilcoxon_signed_rank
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


def main():
    cfg = json.loads(Path("configs/setcover_real.json").read_text())
    out = Path("results/tv2/real.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as stream:
        writer = None
        for name in cfg["meshes"]:
            mesh = load_mesh(f"data/meshes/{name}.stl")
            for seed in range(cfg["seeds"]):
                candidates = generate_candidates(mesh, cfg["candidates"], seed, cfg["mode"],
                                                 cam=cfg["camera"])
                vis = visibility_matrix(mesh, candidates, cfg["camera"])
                for tau in cfg["taus"]:
                    row = dict(mesh=name, seed=seed, **measure(vis, mesh.areas, tau, cfg["time_limit"]))
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
                stream.flush()
    with out.open() as stream:
        rows = list(csv.DictReader(stream))
    summary = []
    for name in cfg["meshes"]:
        for tau in cfg["taus"]:
            group = [r for r in rows if r["mesh"] == name and float(r["tau"]) == tau]
            pairs = [r for r in group if r["ilp_status"] == "optimal"]
            print(name, tau, "certified", len(pairs), "of", len(group))
            if len(pairs) != len(group) or len(pairs) < 30:
                raise RuntimeError("Incomplete paired study. Inspect real.csv before reporting gaps.")
            _, p = wilcoxon_signed_rank([int(r["k"]) for r in pairs],
                                        [float(r["k_ilp"]) for r in pairs])
            stats = dict(mesh=name, tau=tau, p=p,
                         ties=sum(float(r["gap_pct"]) == 0 for r in pairs),
                         possible=sum(r["global_target_feasible"] == "True" for r in pairs),
                         met=sum(r["global_target_met"] == "True" for r in pairs))
            for key in ("coverable_fraction", "covered_fraction_of_coverable", "coverage_global",
                        "ilp_global", "k", "k_ilp", "lp_bound", "gap_pct"):
                values = [float(r[key]) for r in pairs]
                q1, median, q3 = np.percentile(values, [25, 50, 75])
                stats[key] = f"{median:.4f} [{q1:.4f}, {q3:.4f}]"
            summary.append(stats)
    for stats, adjusted in zip(summary, holm([row["p"] for row in summary])):
        stats["p_holm"] = adjusted
    with out.with_name("real_summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    main()
