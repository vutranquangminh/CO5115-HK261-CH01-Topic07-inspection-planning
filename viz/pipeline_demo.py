"""Flight animation of the real two-phase pipeline on one benchmark mesh (video demo).

Usage: python -m viz.pipeline_demo --config configs/pipeline.yaml --mesh BigBen [--seed 0] [--out DIR]

Runs geometry -> setcover -> routing -> tsp through the same stages and config as `python -m experiments`, then
animates every pipeline of the config (at most 4, lkh skipped) flying its collision-free route.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import yaml

from experiments.runner import coverage, default_stages, prepare_instance, tour_length
from routing.distance import _anchors
from routing.search import astar, line_of_sight, string_pull

from .animate import animate_plans, plot_plans


def flight_leg(cands, voxels):
    """leg(u, v) -> (m, 3) collision-free polyline between candidates u and v, built like routing.distance_matrix.

    One EDT for the snapping, then per leg a line-of-sight check or one A* plus string pulling.
    """
    pts = np.asarray(cands, dtype=float)[:, :3]
    grid = voxels.expanded_to(pts)
    flat, res = grid.flat, grid.res
    anchors, cells, _ = _anchors(pts, grid, {})
    local = (anchors - grid.origin) / res + 1.0  # padded frame of FlatGrid, as in routing/distance.py
    nodes = [flat.flat(int(c[0]), int(c[1]), int(c[2])) for c in cells]

    def leg(u, v):
        a, b = tuple(local[u]), tuple(local[v])
        if line_of_sight(flat, a, b):
            poly = [a, b]
        else:
            _, path = astar(flat, nodes[u], nodes[v])
            poly = string_pull(flat, [a, *((x + 1.5, y + 1.5, z + 1.5) for x, y, z in map(flat.unflat, path)), b])
        world = (np.asarray(poly) - 1.0) * res + grid.origin
        return np.vstack([pts[u], world, pts[v]])

    return leg


def build_plans(cfg, mesh_name, seed, stages=None):
    """Prepared instance and one plan per non-lkh pipeline: {name, order (candidate ids), length, coverage}."""
    stages = stages or default_stages()
    mesh_cfg = next(m for m in cfg["meshes"] if m["name"] == mesh_name)
    inst = prepare_instance(mesh_cfg, seed, cfg, stages)
    plans, covers = [], {}
    for p in [p for p in cfg["pipelines"] if p["tsp"] != "lkh"][:4]:
        if p["setcover"] not in covers:
            sel = [int(v) for v in stages["set_cover"](inst.vis, inst.areas, cfg["tau"], p["setcover"])]
            covers[p["setcover"]] = (sel, stages["distance_matrix"](inst.cands[sel, :3], inst.voxels,
                                                                    **cfg.get("distance", {})))
        sel, D = covers[p["setcover"]]
        tour = stages["solve_tour"](D, p["tsp"], start=0, **p.get("tsp_options", {}))
        plans.append({"name": p["name"], "order": [sel[t] for t in tour], "length": tour_length(D, tour),
                      "coverage": coverage(inst.vis, inst.areas, sel)})
    return inst, plans


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m viz.pipeline_demo")
    ap.add_argument("--config", default="configs/pipeline.yaml")
    ap.add_argument("--mesh", default="BigBen")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="results/pipeline_demo/viz")
    ap.add_argument("--fps", type=int, default=15)
    ap.add_argument("--seconds", type=float, default=12.0)
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    inst, plans = build_plans(cfg, args.mesh, args.seed)
    for p in plans:
        print(f"{p['name']}: {len(p['order'])} viewpoints, tour {p['length']:.1f} m, coverage {p['coverage']:.3f}")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    leg = flight_leg(inst.cands, inst.voxels)
    title = f"{args.mesh}, seed {args.seed}: two-phase pipelines (tau {cfg['tau']})"
    frames = animate_plans(inst.mesh, inst.cands, inst.vis, plans, out / f"{args.mesh}.gif", leg=leg, fps=args.fps,
                           seconds=args.seconds, title=title)
    plot_plans(inst.mesh, inst.cands, inst.vis, plans, out / f"{args.mesh}.png", leg=leg, title=title)
    print(f"{out / args.mesh}.gif ({frames} frames), {out / args.mesh}.png")


if __name__ == "__main__":
    main()
