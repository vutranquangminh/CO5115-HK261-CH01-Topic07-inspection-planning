"""Unit tests for TV1 geometry/, interfaces.py, and shared fixtures."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

import interfaces
from geometry import (
    BVH,
    Camera,
    Mesh,
    generate_candidates,
    load_mesh,
    load_visibility_cache,
    make_face_sampler,
    save_visibility_cache,
    simplify_mesh,
    visibility_matrix,
)
from geometry.camera import direction_to_yaw_pitch, yaw_pitch_to_direction
from geometry.candidates import is_inside_mesh, winding_number
from tests.fixtures.visibility_6x4 import (
    EXPECTED_COVER_6X4,
    make_canonical_box_scene,
    make_visibility_6x4,
)


# ---------------------------------------------------------------------------
# 1. Shared fixtures and frozen interfaces
# ---------------------------------------------------------------------------

def test_visibility_6x4_fixture_matches_proposal():
    vis, areas = make_visibility_6x4()
    assert sp.isspmatrix_csr(vis)
    assert vis.shape == (6, 4)
    assert areas.shape == (6,)
    # Viewpoints A (0) and C (2) cover all 6 faces
    covered = np.asarray(vis[:, EXPECTED_COVER_6X4].sum(axis=1)).ravel() > 0
    assert covered.all()
    # No single viewpoint covers all 6 faces
    for j in range(4):
        assert vis[:, j].nnz < 6


def test_frozen_signatures_match_plan():
    import inspect

    sig_load = list(inspect.signature(load_mesh).parameters)
    assert sig_load[:2] == ["path", "target_faces"]

    sig_cand = list(inspect.signature(generate_candidates).parameters)
    assert sig_cand[:4] == ["mesh", "n", "seed", "mode"]

    sig_vis = list(inspect.signature(visibility_matrix).parameters)
    assert sig_vis[:3] == ["mesh", "cands", "cam"]

    assert hasattr(interfaces, "MeshProtocol")


# ---------------------------------------------------------------------------
# 2. Mesh loading, formats, normals, areas, and QEM simplification
# ---------------------------------------------------------------------------

def test_load_unit_box_known_area_and_outward_normals():
    # 2 x 2 x 2 box centred at origin -> 6 faces * 2 triangles = 12 faces, total area = 24
    mesh = load_mesh("box", target_faces=None)
    assert isinstance(mesh, Mesh)
    assert mesh.vertices.ndim == 2 and mesh.vertices.shape[1] == 3
    assert mesh.faces.shape == (12, 3)
    assert mesh.normals.shape == (12, 3)
    assert mesh.areas.shape == (12,)
    assert np.isclose(mesh.areas.sum(), 24.0, atol=1e-9)
    # Outward normal check: centroid dot normal > 0 for origin-centred convex box
    dots = np.einsum("ij,ij->i", mesh.centroids, mesh.normals)
    assert np.all(dots > 0.99)
    assert np.allclose(np.linalg.norm(mesh.normals, axis=1), 1.0, atol=1e-9)


def test_load_stl_and_obj_roundtrip(tmp_path: Path):
    box = load_mesh("box", target_faces=None)
    # Write ASCII OBJ and reload
    obj_path = tmp_path / "box.obj"
    lines = [f"v {v[0]} {v[1]} {v[2]}" for v in box.vertices]
    lines += [f"f {f[0]+1} {f[1]+1} {f[2]+1}" for f in box.faces]
    obj_path.write_text("\n".join(lines) + "\n")

    reloaded = load_mesh(str(obj_path), target_faces=None)
    assert reloaded.faces.shape == (12, 3)
    assert np.isclose(reloaded.areas.sum(), 24.0, atol=1e-6)


def test_load_benchmark_stl_and_simplify_to_target_faces():
    stl_path = Path("data/meshes/BigBen.stl")
    full_mesh = load_mesh(str(stl_path), target_faces=None)
    assert len(full_mesh.faces) == 526
    assert np.all(full_mesh.areas > 0)

    counters: dict = {}
    decimated = load_mesh(str(stl_path), target_faces=200, counters=counters)
    assert len(decimated.faces) <= 200
    assert len(decimated.faces) >= 160
    assert np.all(decimated.areas > 0)
    assert np.allclose(np.linalg.norm(decimated.normals, axis=1), 1.0, atol=1e-9)
    # Surface area stays within 15% of original after moderate decimation
    assert abs(decimated.areas.sum() - full_mesh.areas.sum()) / full_mesh.areas.sum() < 0.15
    assert counters["collapses"] > 0


def test_simplify_high_poly_cylinder_monotone_levels():
    cyl = load_mesh("cylinder_fine", target_faces=None)
    assert len(cyl.faces) >= 800
    prev_faces = len(cyl.faces)
    for target in (500, 300, 150):
        simp = simplify_mesh(cyl, target)
        assert len(simp.faces) <= target
        assert len(simp.faces) < prev_faces
        prev_faces = len(simp.faces)


# ---------------------------------------------------------------------------
# 3. Camera geometry and the 4 visibility checks
# ---------------------------------------------------------------------------

def test_yaw_pitch_direction_roundtrip():
    rng = np.random.default_rng(123)
    dirs = rng.normal(size=(50, 3))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    yp = direction_to_yaw_pitch(dirs)
    recovered = yaw_pitch_to_direction(yp[:, 0], yp[:, 1])
    assert np.allclose(dirs, recovered, atol=1e-9)


def test_four_visibility_checks_each_rejects_independently():
    # Single unit-box mesh: +X face lies at x = +1, normal = (+1, 0, 0)
    mesh = load_mesh("box", target_faces=None)
    plus_x_faces = np.flatnonzero(mesh.normals[:, 0] > 0.99)
    assert len(plus_x_faces) == 2

    cam = Camera(fov_h_deg=90.0, fov_v_deg=60.0, d_min=2.0, d_max=8.0, theta_deg=60.0)

    # Viewpoint 0: at (5, 0, 0) looking along (-1, 0, 0) ->yaw=pi, pitch=0 -> SEES +X faces ONLY
    vp_good = np.array([[5.0, 0.0, 0.0, np.pi, 0.0]])
    # Viewpoint 1 (fails check 1 frustum): at (5, 0, 0) looking away (+1, 0, 0) -> yaw=0
    vp_bad_fov = np.array([[5.0, 0.0, 0.0, 0.0, 0.0]])
    # Viewpoint 2 (fails check 2 range d_max): at (20, 0, 0) looking (-1, 0, 0)
    vp_too_far = np.array([[20.0, 0.0, 0.0, np.pi, 0.0]])
    # Viewpoint 3 (fails check 2 range d_min): at (1.5, 0, 0) looking (-1, 0, 0) (dist ~ 0.6 < 2.0)
    vp_too_close = np.array([[1.5, 0.0, 0.0, np.pi, 0.0]])
    # Viewpoint 4 (fails check 3 incidence > 60 deg): grazing angle from (1.2, 5.0, 0) looking at (1, 0, 0)
    grazing_dir = np.array([1.0, 0.0, 0.0]) - np.array([1.2, 5.0, 0.0])
    yp_grazing = direction_to_yaw_pitch(grazing_dir[None, :])[0]
    vp_grazing = np.array([[1.2, 5.0, 0.0, yp_grazing[0], yp_grazing[1]]])

    cands = np.vstack([vp_good, vp_bad_fov, vp_too_far, vp_too_close, vp_grazing])
    vis = visibility_matrix(mesh, cands, cam)

    assert vis.shape == (12, 5)
    assert set(vis[:, 0].nonzero()[0]) == set(plus_x_faces)
    assert vis[:, 1].nnz == 0
    assert vis[:, 2].nnz == 0
    assert vis[:, 3].nnz == 0
    assert vis[plus_x_faces, 4].nnz == 0


def test_occlusion_blocks_face_behind_wall():
    # L-shaped building has self-occlusion: a camera facing the inner wall through the wing is blocked
    l_mesh = load_mesh("l_building", target_faces=None)
    cands = generate_candidates(l_mesh, 80, seed=7, mode="normal")
    cam = {"fov_h_deg": 90.0, "fov_v_deg": 60.0, "d_min": 1.0, "d_max": 25.0, "theta_deg": 65.0}

    cnt_bvh: dict = {}
    cnt_bf: dict = {}
    vis_bvh = visibility_matrix(l_mesh, cands, cam, method="bvh", counters=cnt_bvh)
    vis_bf = visibility_matrix(l_mesh, cands, cam, method="bruteforce", counters=cnt_bf)

    # Exact 0/1 agreement between BVH and brute-force Moller-Trumbore
    assert (vis_bvh != vis_bf).nnz == 0
    assert cnt_bvh["rays_cast"] == cnt_bf["rays_cast"] > 0
    # Occlusion actually rejected rays (visible_pairs < rays_cast on non-convex L-building)
    assert cnt_bvh["visible_pairs"] < cnt_bvh["rays_cast"]
    # BVH tests strictly fewer ray-triangle pairs than brute force
    assert cnt_bvh["ray_tri_tests"] < cnt_bf["ray_tri_tests"]


def test_canonical_six_cameras_cover_entire_box():
    mesh, cands, cam = make_canonical_box_scene()
    vis = visibility_matrix(mesh, cands, cam)
    assert vis.shape == (12, 6)
    # Each of the 6 axis cameras sees exactly the 2 triangles of its facing side
    assert np.all(np.asarray(vis.sum(axis=0)).ravel() == 2)
    assert np.all(np.asarray(vis.sum(axis=1)).ravel() == 1)


def test_camera_dict_with_partial_keys_works_for_runner_smoke():
    # Minh's configs/runner_smoke.yaml passes camera: {d_max: 8.0}
    mesh = load_mesh("box", target_faces=200)
    cands = generate_candidates(mesh, 30, seed=0, mode="uniform")
    counters: dict = {}
    vis = visibility_matrix(mesh, cands, {"d_max": 8.0}, counters=counters)
    assert sp.isspmatrix_csr(vis)
    assert vis.shape == (len(mesh.faces), 30)
    assert counters["rays_cast"] >= counters["visible_pairs"]


# ---------------------------------------------------------------------------
# 4. BVH correctness and candidate sampling properties
# ---------------------------------------------------------------------------

def test_bvh_matches_bruteforce_on_real_stl_mesh():
    mesh = load_mesh("data/meshes/hoa_hakanaia.stl", target_faces=None)
    cands = generate_candidates(mesh, 60, seed=42, mode="hybrid")
    cam = Camera(fov_h_deg=90.0, fov_v_deg=60.0, d_min=1.0, d_max=20.0, theta_deg=60.0)

    vis_bvh = visibility_matrix(mesh, cands, cam, method="bvh")
    vis_bf = visibility_matrix(mesh, cands, cam, method="bruteforce")
    assert (vis_bvh != vis_bf).nnz == 0


def test_inside_mesh_detection_on_box():
    mesh = load_mesh("box", target_faces=None)  # [-1, 1]^3
    pts = np.array([
        [0.0, 0.0, 0.0],     # strictly inside
        [0.4, -0.3, 0.2],    # strictly inside
        [0.99, 0.0, 0.0],    # 1 cm inside the +x face
        [1.01, 0.0, 0.0],    # 1 cm outside the +x face
        [3.0, 0.0, 0.0],     # outside
        [0.0, -2.5, 1.5],    # outside
    ])
    assert is_inside_mesh(mesh, pts).tolist() == [True, True, True, False, False, False]
    assert np.allclose(winding_number(mesh, pts[:2]), 1.0, atol=1e-9)
    assert np.allclose(winding_number(mesh, pts[4:]), 0.0, atol=1e-9)


def test_inside_mesh_on_bigben_which_is_not_watertight():
    mesh = load_mesh("data/meshes/BigBen.stl", target_faces=None)
    assert not _is_closed(mesh.faces)  # the old ray-parity test never ran on this mesh
    eps = 0.05
    inward = is_inside_mesh(mesh, mesh.centroids - eps * mesh.normals)
    outward = is_inside_mesh(mesh, mesh.centroids + eps * mesh.normals)
    assert inward.mean() >= 0.99
    assert not outward.any()


def test_open_sheet_has_no_inside():
    # unit square in z = 0 with a normal along +z: no volume, so nothing is inside
    v = np.array([[0, 0, 0], [4, 0, 0], [4, 4, 0], [0, 4, 0]], dtype=float)
    f = np.array([[0, 1, 2], [0, 2, 3]])
    sheet = Mesh.from_indexed(v, f)
    pts = np.array([[2, 2, 0.5], [2, 2, -0.5], [1, 1, 0.1], [3, 1, -0.1]], dtype=float)
    assert not is_inside_mesh(sheet, pts).any()


def test_coincident_faces_are_removed_when_the_mesh_is_built():
    box = load_mesh("box", target_faces=None)
    v, f = box.vertices, box.faces
    opposite = f[:1][:, ::-1]      # same triangle, reversed: a double-sided membrane
    same = f[1:2]                  # same triangle, same orientation: a plain duplicate
    mesh = Mesh.from_indexed(v, np.vstack([f, opposite, same]))
    assert len(mesh.faces) == len(f) - 1                 # face 0 and its reverse are gone, face 1 kept once
    assert np.isclose(mesh.areas.sum(), box.areas.sum() - box.areas[0])


def _is_closed(faces: np.ndarray) -> bool:
    edges = np.sort(np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    return bool(np.all(counts % 2 == 0))


@pytest.mark.parametrize("mode", ["normal", "uniform", "hybrid"])
def test_generate_candidates_deterministic_and_collision_free(mode: str):
    mesh = load_mesh("l_building", target_faces=None)
    c1 = generate_candidates(mesh, 50, seed=99, mode=mode)
    c2 = generate_candidates(mesh, 50, seed=99, mode=mode)
    c3 = generate_candidates(mesh, 50, seed=100, mode=mode)

    assert c1.shape == (50, 5)
    assert np.allclose(c1, c2)
    assert not np.allclose(c1, c3)
    # Yaw in [-pi, pi], pitch in [-pi/2, pi/2]
    assert np.all((c1[:, 3] >= -np.pi - 1e-9) & (c1[:, 3] <= np.pi + 1e-9))
    assert np.all((c1[:, 4] >= -0.5 * np.pi - 1e-9) & (c1[:, 4] <= 0.5 * np.pi + 1e-9))
    # None of the generated candidates lie inside the closed mesh
    assert not np.any(is_inside_mesh(mesh, c1[:, :3]))


@pytest.mark.parametrize("name", ["BigBen", "solarPlant", "hoa_hakanaia", "mbs_3k"])
def test_candidates_on_benchmark_meshes_are_outside_and_above_ground(name: str):
    mesh = load_mesh(f"data/meshes/{name}.stl", target_faces=None)
    ground = mesh.bounds[0, 2] + 0.4
    rejected = 0
    for seed in range(3):
        for mode in ("normal", "uniform"):
            counters: dict = {}
            c = generate_candidates(mesh, 200, seed=seed, mode=mode, counters=counters)
            rejected += counters["rejected_inside"]
            assert len(c) == 200
            assert np.all(c[:, 2] >= ground - 1e-9)
            assert not is_inside_mesh(mesh, c[:, :3]).any()
    if name in ("BigBen", "mbs_3k"):
        # uniform sampling does land inside these two, so the inside test is really running
        assert rejected > 0


def test_z_min_none_keeps_candidates_below_the_lowest_vertex():
    mesh = load_mesh("data/meshes/solarPlant.stl", target_faces=None)
    c = generate_candidates(mesh, 300, seed=0, mode="uniform", z_min=None)
    assert np.any(c[:, 2] < mesh.bounds[0, 2])


def test_face_sampler_for_bircher_sees_target_face():
    mesh = load_mesh("box", target_faces=None)
    cam = Camera(fov_h_deg=90.0, fov_v_deg=60.0, d_min=1.0, d_max=8.0, theta_deg=60.0)
    sample_fn = make_face_sampler(mesh, cam)
    rng = np.random.default_rng(11)
    for f in (0, 5, 11):
        vps = sample_fn(f, 8, rng)
        assert vps.shape == (8, 5)
        vis = visibility_matrix(mesh, vps, cam)
        assert np.all(vis[f, :].toarray() == 1)


# ---------------------------------------------------------------------------
# 5. Shared Vis_<mesh>_<seed>.npz cache
# ---------------------------------------------------------------------------

def test_visibility_cache_roundtrip_and_scipy_load_npz(tmp_path: Path):
    vis, areas = make_visibility_6x4()
    cands = np.zeros((4, 5), dtype=float)
    path = save_visibility_cache("toy", 42, vis, cands=cands, areas=areas, cache_dir=tmp_path)
    assert path.name == "Vis_toy_42.npz"

    # Direct scipy.sparse.load_npz compatibility
    vis_sp = sp.load_npz(path)
    assert (vis_sp != vis).nnz == 0

    # Full bundle load
    loaded = load_visibility_cache("toy", 42, cache_dir=tmp_path)
    assert (loaded["vis"] != vis).nnz == 0
    assert np.allclose(loaded["areas"], areas)
    assert np.allclose(loaded["cands"], cands)


# ---------------------------------------------------------------------------
# 6. Binary STL, FC-Planner MBS mesh, cone frustum, error guards, and study helpers
# ---------------------------------------------------------------------------

def test_binary_stl_roundtrip_and_mbs_benchmark(tmp_path: Path):
    from geometry import write_binary_stl

    bridge = load_mesh("bridge", target_faces=None)
    bin_path = write_binary_stl(bridge, tmp_path / "bridge_bin.stl")
    reloaded = load_mesh(bin_path, target_faces=None)
    assert len(reloaded.faces) == len(bridge.faces)
    assert np.isclose(reloaded.areas.sum(), bridge.areas.sum(), rtol=1e-5)

    mbs = load_mesh("mbs", target_faces=500)
    assert len(mbs.faces) <= 500
    assert mbs.areas.sum() > 1000.0


def test_cone_frustum_and_invalid_inputs_fail_loudly():
    mesh = load_mesh("box", target_faces=None)
    cands = generate_candidates(mesh, 10, seed=3, mode="normal")
    vis_cone = visibility_matrix(mesh, cands, {"fov_deg": 90.0, "d_min": 1.0, "d_max": 8.0})
    assert vis_cone.shape == (12, 10)

    with pytest.raises(ValueError):
        Camera(d_min=5.0, d_max=2.0)
    with pytest.raises(ValueError):
        generate_candidates(mesh, 5, seed=0, mode="invalid_mode")
    with pytest.raises(ValueError):
        visibility_matrix(mesh, np.zeros((5, 3)), None)
    with pytest.raises(FileNotFoundError):
        load_mesh("nonexistent_mesh_file.stl", None)


def test_study_loglog_and_holm_statistics():
    from geometry.study import fit_loglog, holm_adjust, paired_wilcoxon_summary

    xs = np.array([100.0, 200.0, 400.0, 800.0, 1600.0])
    ys = 3.5 * (xs ** 2.0)
    fit = fit_loglog(xs, ys)
    assert np.isclose(fit["slope"], 2.0, atol=1e-9)
    assert np.isclose(fit["r2"], 1.0, atol=1e-9)

    adj = holm_adjust([0.01, 0.04, 0.03, 0.20])
    # Sorted: 0.01*4=0.04, 0.03*3=0.09, 0.04*2=0.08->max(0.09,0.08)=0.09, 0.20*1=0.20
    assert np.allclose(adj, [0.04, 0.09, 0.09, 0.20])

    rng = np.random.default_rng(0)
    a = rng.uniform(95.0, 99.0, size=30)
    b = a - rng.uniform(5.0, 10.0, size=30)
    stat = paired_wilcoxon_summary(a, b)
    assert stat["p_raw"] < 1e-4
    assert stat["median_diff"] > 5.0

