"""Demo CLI: build the video material (corner counterexample, box scene) as GIF + PNG.

Usage: python -m viz --out results/tv5/viz [--config configs/tv5_study.json] [--study results/tv5] [--fps 15]
       [--seconds 12]
Also writes <out>/index.html, the interactive 3D viewer (make serve).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path

from extensions import (aco_joint, box_scene, corner_instance, distance_aware_greedy, exact_small,
                        tour_length)

from .animate import animate_plans, plot_plans
from .web import scene_data, write_site

_ACO_KEYS = ("n_ants", "n_iter", "alpha", "beta", "rho", "local_search")
FIG_DIR = Path("report/figures/tv5")
STUDY_FIGS = [("ablation_lambda.png", "E1: median tour length and viewpoints vs lambda (tuning seeds)"),
              ("gap_box.png", "E2: optimality gap vs the exact subset DP, small instances"),
              ("compare_box.png", "E3: tour length per method, 30 report instances"),
              ("scaling_loglog.png", "E5: running time vs number of candidates (log-log)"),
              ("exact_scaling.png", "E5: exact subset DP time vs n")]


def _load_config(path):
    """Return (lam, aco kwargs); missing file or missing keys fall back to lam=1.0 and aco_joint defaults."""
    if not path or not Path(path).is_file():
        return 1.0, {}
    cfg = json.loads(Path(path).read_text())
    aco = cfg.get("aco", {})
    return float(cfg.get("lam", 1.0)), {k: aco[k] for k in _ACO_KEYS if k in aco}


def _emit(name, scene_mesh, cands, Vis, plans, out_dir, leg, fps, seconds, title):
    gif, png = out_dir / f"{name}.gif", out_dir / f"{name}.png"
    frames = animate_plans(scene_mesh, cands, Vis, plans, gif, leg=leg, fps=fps, seconds=seconds, title=title)
    plot_plans(scene_mesh, cands, Vis, plans, png, leg=leg, title=title)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy(png, FIG_DIR / png.name)
    return gif, png, frames


def main() -> None:
    ap = argparse.ArgumentParser(prog="python -m viz")
    ap.add_argument("--out", default="results/tv5/viz")
    ap.add_argument("--config", default=None)
    ap.add_argument("--study", default="results/tv5", help="study output folder (figures, summary.md) for the viewer")
    ap.add_argument("--fps", type=int, default=15)
    ap.add_argument("--seconds", type=float, default=12.0)
    args = ap.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    lam, aco_kw = _load_config(args.config)

    s = corner_instance()
    ex = exact_small(s.Vis, s.areas, s.tau, s.D)
    plans = [{"name": "two-phase", "order": ex["two_phase"]["order"]},
             {"name": "joint", "order": ex["joint"]["order"]}]
    gif, png, frames = _emit("corner", s.mesh, s.cands, s.Vis, plans, out_dir, None, args.fps, args.seconds,
                             "Two-phase vs joint: corner counterexample")
    site = [scene_data("corner", "Corner counterexample", s.mesh, s.cands, s.Vis, plans, tau=s.tau, labels=s.names)]
    lens = ", ".join(f"{p['name']} len {tour_length(s.D, p['order']):.2f} ({len(p['order'])} vp)" for p in plans)
    print(f"{gif} ({frames} frames), {png}: {lens}")

    b = box_scene(seed=0, n_cands=300)
    tau = 0.95
    plans = [
        {"name": "two-phase greedy", "order": distance_aware_greedy(b.Vis, b.areas, tau, b.D, lam=0.0)},
        {"name": "distance-aware greedy", "order": distance_aware_greedy(b.Vis, b.areas, tau, b.D, lam=lam)},
        {"name": "ACO", "order": aco_joint(b.Vis, b.areas, tau, b.D, seed=0, **aco_kw)},
    ]
    gif, png, frames = _emit("box", b.mesh, b.cands, b.Vis, plans, out_dir, b.leg, args.fps, args.seconds,
                             "Coverage planning around a box building")
    site.append(scene_data("box", "Box building", b.mesh, b.cands, b.Vis, plans, leg=b.leg, tau=tau))
    lens = ", ".join(f"{p['name']} len {tour_length(b.D, p['order']):.2f} ({len(p['order'])} vp)" for p in plans)
    print(f"{gif} ({frames} frames), {png}: {lens}")

    study = Path(args.study)
    figures = [{"src": f"{n}.gif", "caption": c} for n, c in
               (("corner", "Corner counterexample: two-phase vs joint"), ("box", "Box building: three plans"))]
    figures += [{"src": os.path.relpath(study / f, out_dir), "caption": c} for f, c in STUDY_FIGS if (study / f).is_file()]
    summary = (study / "summary.md").read_text() if (study / "summary.md").is_file() else None
    print(write_site(site, out_dir / "index.html", figures, summary), "(make serve, then http://localhost:8000/viz/)")


if __name__ == "__main__":
    main()
