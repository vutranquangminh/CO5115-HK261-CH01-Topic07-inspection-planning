"""Unit tests of TV5 viz/: static PNG and animated GIF of several plans (tiny inputs, corner counterexample)."""
from __future__ import annotations

import json

import numpy as np
import pytest

from extensions import corner_instance
from viz import animate_plans, plot_plans
from viz.web import scene_data, write_site


@pytest.fixture(scope="module")
def corner():
    return corner_instance()


def plans_of(c):
    return [{"name": "two-phase", "order": [0, 1]}, {"name": "joint", "order": [2, 3, 4]}]


def test_plot_plans_writes_png_and_creates_parent(corner, tmp_path):
    out = tmp_path / "sub" / "dir" / "corner.png"
    plot_plans(corner.mesh, corner.cands, corner.Vis, plans_of(corner), out, title="t")
    assert out.stat().st_size > 0
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_plot_plans_with_leg_callable_and_single_plan(corner, tmp_path):
    pos = corner.cands[:, :3]
    leg = lambda u, v: np.array([pos[u], pos[v]])  # noqa: E731
    out = tmp_path / "one.png"
    plot_plans(corner.mesh, corner.cands, corner.Vis, plans_of(corner)[:1], str(out), leg=leg)
    assert out.stat().st_size > 0


def test_animate_plans_gif_returns_frame_count(corner, tmp_path):
    out = tmp_path / "out" / "corner.gif"
    n = animate_plans(corner.mesh, corner.cands, corner.Vis, plans_of(corner), out, fps=3, seconds=1, title="t")
    assert n == 3  # max(2, round(fps*seconds))
    assert out.stat().st_size > 0
    assert out.read_bytes()[:4] == b"GIF8"


def test_animate_plans_minimum_two_frames_and_leg(corner, tmp_path):
    pos = corner.cands[:, :3]
    leg = lambda u, v: np.array([pos[u], pos[v]])  # noqa: E731
    out = tmp_path / "min.gif"
    n = animate_plans(corner.mesh, corner.cands, corner.Vis, plans_of(corner)[1:], out, leg=leg, fps=1, seconds=0.1)
    assert n == 2
    assert out.stat().st_size > 0


def test_animate_plans_unknown_extension_raises(corner, tmp_path):
    with pytest.raises(ValueError):
        animate_plans(corner.mesh, corner.cands, corner.Vis, plans_of(corner), tmp_path / "x.avi", fps=3, seconds=1)


def test_write_site_inlines_scene_data(corner, tmp_path):
    sc = scene_data("corner", "t", corner.mesh, corner.cands, corner.Vis, plans_of(corner), tau=1.0,
                    labels=corner.names)
    joint = sc["plans"][1]
    assert joint["labels"] == ["B1", "B2", "B3"]
    assert len(joint["first"]) == 12 and len(joint["seen"]) == 3
    assert joint["length"] == pytest.approx(0.4)  # 4 * eps: the joint tour of the counterexample
    out = write_site([sc], tmp_path / "site" / "index.html", figures=[{"src": "x.png", "caption": "c"}],
                     summary="# s </script>")
    html = out.read_text()
    assert "__DATA__" not in html and "</script>\"" not in html
    data = json.loads(html.split("const DATA = ", 1)[1].split(";\n", 1)[0])
    assert data["scenes"][0]["plans"][0]["order"] == [0, 1]
    assert data["summary"] == "# s </script>"


def test_pipeline_demo_legs_match_real_pipeline():
    """Real stages on the smallest benchmark mesh: each flight leg joins its two viewpoints, stays out of blocked
    voxels, and the flown loop matches the tour length of D (the grid differs slightly, so 2% tolerance)."""
    from viz.pipeline_demo import build_plans, flight_leg

    cfg = {"tau": 0.9, "candidates": {"n": 40, "mode": "normal"}, "voxels": {"res": 1.0, "inflate": 1.0},
           "camera": {"fov_h_deg": 90.0, "fov_v_deg": 60.0, "d_min": 1.5, "d_max": 18.0, "theta_deg": 60.0},
           "distance": {"method": "astar", "smooth": True},
           "meshes": [{"name": "hoa", "path": "data/meshes/hoa_hakanaia.stl"}],
           "pipelines": [{"name": "greedy+2opt", "setcover": "greedy", "tsp": "2opt"},
                         {"name": "greedy+lkh", "setcover": "greedy", "tsp": "lkh"}]}
    inst, plans = build_plans(cfg, "hoa", seed=0)
    assert [p["name"] for p in plans] == ["greedy+2opt"]  # lkh is skipped
    leg = flight_leg(inst.cands, inst.voxels)
    grid = inst.voxels.expanded_to(inst.cands[:, :3])
    order = plans[0]["order"]
    flown = 0.0
    for a, b in zip(order, order[1:] + order[:1]):
        seg = leg(a, b)
        assert np.allclose(seg[0], inst.cands[a, :3]) and np.allclose(seg[-1], inst.cands[b, :3])
        inner = grid.world_to_index(seg[2:-2]) if len(seg) > 4 else np.zeros((0, 3), dtype=int)
        assert not grid.blocked[inner[:, 0], inner[:, 1], inner[:, 2]].any()
        flown += float(np.linalg.norm(np.diff(seg, axis=0), axis=1).sum())
    assert flown == pytest.approx(plans[0]["length"], rel=0.02)
    assert plans[0]["coverage"] > 0


def test_every_part_of_the_video_demo_runs(tmp_path, capsys):
    import yaml
    from viz.demo import PARTS, Demo

    cfg = yaml.safe_load(open("configs/pipeline.yaml", encoding="utf-8"))
    cfg.pop("cache_dir")
    cfg["candidates"] = {"n": 40, "mode": "normal"}
    demo = Demo(cfg, "hoa_hakanaia", 0, tmp_path, pause=False)
    for part in PARTS.values():
        part(demo)
    text = capsys.readouterr().out
    assert "greedy  A B C" in text and "ilp     B C" in text  # the six-triangle example
    assert "same length: True" in text  # A* against Dijkstra
    assert "20.0 m" in text and "0.4 m" in text  # the corner counterexample
    assert {p.name for p in tmp_path.iterdir()} == {"tv1_one_viewpoint.png", "tv3_nn_2opt.png", "tv5_corner.gif"}
