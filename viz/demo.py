"""Live terminal demo for the video: one part per member, on the real modules.

Usage: python -m viz.demo {tv1,tv2,tv4,tv3,tv5,all} [--mesh solarPlant] [--seed 0] [--no-pause] [--out DIR]

Uses configs/pipeline.yaml, so candidates, camera, voxels and tau are the team settings. Each step waits for Enter,
so the speaker sets the pace. One seed shows how the code works; the report numbers come from the 30-seed studies.
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
import webbrowser
from pathlib import Path

import numpy as np
import yaml

from experiments.runner import coverage, default_stages, prepare_instance
from extensions import aco_joint, corner_instance, distance_aware_greedy, exact_small, tour_length
from geometry import visibility_matrix
from routing import distance_matrix
from routing.metric import max_triangle_violation
from routing.search import astar, dijkstra
from setcover import set_cover
from tsp import solve_tour

from .animate import animate_plans, plot_plans
from .pipeline_demo import flight_leg

SPEAKERS = {"tv1": "Nguyễn Hoàng Việt (TV1): geometry and visibility", "tv2": "Phạm Thành Đạt (TV2): set cover",
            "tv4": "Vũ Trần Quang Minh (TV4): collision-free distances", "tv3": "Thiều Huy Hoàng (TV3): TSP",
            "tv5": "Tiến Trần (TV5): joint viewpoint selection and routing"}


class Demo:
    """Shared state of the parts: the instance, the ILP cover and its distances, each computed once."""

    def __init__(self, cfg: dict, mesh: str, seed: int, out: Path, pause: bool):
        self.cfg, self.mesh, self.seed, self.out, self.pause = cfg, mesh, seed, out, pause
        self._inst = self._cover = None

    def step(self, title: str) -> None:
        if self.pause:
            input("\n[Enter] ")
        print(f"\n--- {title}", flush=True)

    def show(self, path: Path) -> None:
        print(f"    saved {path}")
        if self.pause:
            webbrowser.open(path.resolve().as_uri())

    @property
    def inst(self):
        if self._inst is None:
            mesh_cfg = next(m for m in self.cfg["meshes"] if m["name"] == self.mesh)
            self._inst = prepare_instance(mesh_cfg, self.seed, self.cfg, default_stages())
        return self._inst

    @property
    def cover(self):
        """(ILP viewpoints, their flight distances, counters of the distance matrix)."""
        if self._cover is None:
            i, c = self.inst, {}
            sel = [int(v) for v in set_cover(i.vis, i.areas, self.cfg["tau"], "ilp")]
            self._cover = sel, distance_matrix(i.cands[sel, :3], i.voxels, counters=c, **self.cfg["distance"]), c
        return self._cover


def tv1(d: Demo) -> None:
    d.step("Mesh and candidate viewpoints")
    i, c = d.inst, {}
    print(f"    {d.mesh}: {len(i.areas)} triangles, {i.areas.sum():.0f} m2, {len(i.cands)} feasible candidates")
    d.step("Four visibility checks: pairs left after each one")
    vis = visibility_matrix(i.mesh, i.cands, d.cfg["camera"], counters=c)
    total = vis.shape[0] * vis.shape[1]
    for name, n in (("all pairs", total), ("1. range", c["pass_range"]), ("2. field of view", c["pass_frustum"]),
                    ("3. incidence angle", c["pass_incidence"]), ("4. line of sight", vis.nnz)):
        print(f"    {name:<20}{n:>9,}{100 * n / total:>8.2f} %")
    d.step("BVH: triangle tests per ray")
    rays = c["pass_incidence"]
    print(f"    brute force {vis.shape[0]}, BVH {c['ray_tri_tests'] / rays:.1f} ({rays:,} rays)")
    d.step("What one viewpoint sees (orange)")
    best = int(np.asarray(vis.T @ i.areas).argmax())
    png = d.out / "tv1_one_viewpoint.png"
    plot_plans(i.mesh, i.cands, vis, [{"name": f"viewpoint {best}", "order": [best]}], png)
    d.show(png)


def tv2(d: Demo) -> None:
    d.step("Greedy is not optimal: A sees 1234, B sees 125, C sees 346")
    toy = np.array([[1, 1, 0], [1, 1, 0], [1, 0, 1], [1, 0, 1], [0, 1, 0], [0, 0, 1]])
    for m in ("greedy", "ilp"):
        print(f"    {m:<8}{' '.join(sorted('ABC'[v] for v in set_cover(toy, np.ones(6), 1.0, m)))}")
    d.step(f"{d.mesh}, tau = {d.cfg['tau']} of the coverable area")
    i, sizes = d.inst, {}
    for m in ("greedy", "lazy", "ilp"):
        c: dict = {}
        sel = set_cover(i.vis, i.areas, d.cfg["tau"], m, counters=c)
        sizes[m] = sel
        note = f"certificate: {c['ilp_status']}" if m == "ilp" else ""
        print(f"    {m:<8}{len(sel):>4} viewpoints, {100 * coverage(i.vis, i.areas, sel):.1f} % of the mesh  {note}")
    print(f"    lazy picks the same sequence as greedy: {list(sizes['greedy']) == list(sizes['lazy'])}")
    print(f"    gap of greedy to the optimum: {100 * (len(sizes['greedy']) / len(sizes['ilp']) - 1):.1f} %")


def tv4(d: Demo) -> None:
    d.step("Voxel grid around the building")
    i = d.inst
    vox = d.cfg["voxels"]
    margin = vox["inflate"] + np.sqrt(3) * vox["res"] / 2
    print(f"    cell {vox['res']} m, blocked margin {margin:.2f} m, {int(i.voxels.blocked.sum()):,} blocked cells")
    d.step("Distances between the chosen viewpoints")
    sel, D, c = d.cover
    pts = i.cands[sel, :3]
    straight = np.linalg.norm(pts[:, None] - pts[None], axis=2)
    a, b = np.unravel_index((D - straight).argmax(), D.shape)
    print(f"    {c['los_pairs']} pairs in direct line of sight, {c['searched_pairs']} pairs need a search")
    print(f"    largest detour: straight line {straight[a, b]:.1f} m, flight {D[a, b]:.1f} m")
    print(f"    largest triangle inequality violation: {max(0.0, max_triangle_violation(D)):.1e} m")
    d.step("The same pair with Dijkstra and with A*")
    grid = i.voxels.expanded_to(pts)
    ca, cb = (grid.flat.flat(*map(int, grid.world_to_index(pts[[v]])[0])) for v in (a, b))
    cd: dict = {}
    cs: dict = {}
    dist = dijkstra(grid.flat, ca, {cb}, cd)[0][cb]
    cost = astar(grid.flat, ca, cb, cs)[0]
    print(f"    Dijkstra expands {cd['nodes_expanded']:,} cells, A* {cs['nodes_expanded']:,}; "
          f"same length: {bool(np.isclose(dist, cost))}")


def tv3(d: Demo) -> None:
    d.step("Tours through the viewpoints of the ILP cover")
    sel, D, _ = d.cover
    ref = "heldkarp" if len(sel) <= 16 else "lkh"
    methods = ["nn", "doubletree", "christofides", "2opt"]
    has_lkh = bool(os.environ.get("LKH_BIN") or shutil.which("LKH"))
    if has_lkh:
        methods.append("lkh")
    if ref == "heldkarp":
        methods.append(ref)
    length = {m: tour_length(D, solve_tour(D, m)) for m in methods}
    best = length.get(ref)
    for m, x in length.items():
        print(f"    {m:<14}{x:>8.1f} m" + (f"{100 * (x / best - 1):>8.1f} % above {ref}" if best else ""))
    if not has_lkh:
        print("    LKH skipped: set LKH_BIN to include it")
    d.step("Nearest neighbour and 2-opt side by side")
    i = d.inst
    plans = [{"name": m, "order": [sel[t] for t in solve_tour(D, m)]} for m in ("nn", "2opt")]
    png = d.out / "tv3_nn_2opt.png"
    plot_plans(i.mesh, i.cands, i.vis, plans, png, leg=flight_leg(i.cands, i.voxels))
    d.show(png)


def tv5(d: Demo) -> None:
    d.step("Corner counterexample: optimal phases, bad result")
    s = corner_instance()
    ex = exact_small(s.Vis, s.areas, s.tau, s.D)
    plans = []
    for name, key in (("two-phase", "two_phase"), ("joint", "joint")):
        order = ex[key]["order"]
        plans.append({"name": name, "order": order})
        print(f"    {name:<10}{' '.join(s.names[v] for v in order):<10}{tour_length(s.D, order):>6.1f} m")
    gif = d.out / "tv5_corner.gif"
    animate_plans(s.mesh, s.cands, s.Vis, plans, gif, seconds=6)
    d.show(gif)
    d.step(f"Joint methods on {d.mesh}: distances between all {len(d.inst.cands)} candidates first")
    i = d.inst
    sel, _, _ = d.cover
    D = distance_matrix(i.cands[:, :3], i.voxels, allow_unreachable=True, **d.cfg["distance"])
    ok = np.flatnonzero(np.isfinite(D[sel[0]]))  # candidates the UAV can reach from the cover
    vis, D, pos = i.vis[:, ok], D[np.ix_(ok, ok)], {int(v): k for k, v in enumerate(ok)}
    seen = i.areas[np.asarray(i.vis.sum(axis=1)).ravel() > 0].sum()
    tau = d.cfg["tau"] * seen / i.areas.sum()  # extensions/ measures tau on the whole mesh
    cover = [pos[v] for v in sel]
    plans = {"ILP + 2-opt": [cover[t] for t in solve_tour(D[np.ix_(cover, cover)], "2opt")],
             "distance-aware greedy": distance_aware_greedy(vis, i.areas, tau, D, lam=1.0),
             "ACO": aco_joint(vis, i.areas, tau, D, alpha=2.0, beta=4.0, rho=0.3, seed=d.seed)}
    for name, p in plans.items():
        print(f"    {name:<24}{len(p):>4} viewpoints{tour_length(D, p):>9.1f} m")


PARTS = {"tv1": tv1, "tv2": tv2, "tv4": tv4, "tv3": tv3, "tv5": tv5}  # speaking order


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")  # Windows consoles default to a legacy code page
    ap = argparse.ArgumentParser(prog="python -m viz.demo")
    ap.add_argument("part", choices=[*PARTS, "all"])
    ap.add_argument("--config", default="configs/pipeline.yaml")
    ap.add_argument("--mesh", default="solarPlant")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="results/demo")
    ap.add_argument("--no-pause", action="store_true", help="run straight through and open no pictures")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    cfg.pop("cache_dir", None)  # the demo leaves the shared cache alone
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    demo = Demo(cfg, args.mesh, args.seed, out, not args.no_pause)
    for name in PARTS if args.part == "all" else [args.part]:
        print(f"\n=== {SPEAKERS[name]}")
        PARTS[name](demo)
    print(f"\nOne seed ({args.seed}) on one mesh: this shows the code running. Results use 30 seeds, see report/.")


if __name__ == "__main__":
    main()
