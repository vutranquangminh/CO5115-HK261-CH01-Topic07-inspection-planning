import math

import numpy as np
import pytest
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra as scipy_dijkstra

from routing import (
    UnreachableError,
    build_voxels,
    distance_matrix,
    max_triangle_violation,
    metric_closure,
)
from routing.search import astar, dijkstra, line_of_sight
from routing.voxels import FlatGrid, VoxelGrid
from tests.synthetic_meshes import box, l_house, points_outside


# ---------------------------------------------------------------- voxels

def test_box_is_solid_and_surroundings_are_free():
    grid = build_voxels(box(), res=0.25, inflate=0.0)
    assert not grid.is_free([[0.0, 0.0, 0.0]])[0]  # interior is filled
    assert not grid.is_free([[0.99, 0.0, 0.0]])[0]  # just under the surface
    assert grid.is_free([[1.4, 0.0, 0.0]])[0]
    assert grid.is_free([[50.0, 0.0, 0.0]])[0]  # outside the grid is free
    # A 2 m cube holds 8^3 cells at 0.25 m; faces on cell boundaries add at most one layer.
    assert 8**3 <= grid.stats["n_solid"] <= 10**3


def test_inflation_blocks_cells_within_the_uav_radius():
    grid = build_voxels(box(), res=0.25, inflate=0.5)
    assert not grid.is_free([[1.3, 0.0, 0.0]])[0]  # 0.3 m from the face
    assert grid.is_free([[2.2, 0.0, 0.0]])[0]  # 1.2 m from the face
    bare = build_voxels(box(), res=0.25, inflate=0.0)
    assert grid.stats["n_blocked"] > bare.stats["n_blocked"]


def test_conservative_blocks_more():
    normal = build_voxels(box(), res=0.25, inflate=0.5)
    safe = build_voxels(box(), res=0.25, inflate=0.5, conservative=True)
    assert safe.stats["n_blocked"] > normal.stats["n_blocked"]


def test_l_house_notch_is_free():
    grid = build_voxels(l_house(), res=0.25, inflate=0.0)
    assert not grid.is_free([[3.0, 1.0, 1.0]])[0]  # wing along x
    assert not grid.is_free([[1.0, 3.0, 1.0]])[0]  # wing along y
    assert grid.is_free([[3.0, 3.0, 1.0]])[0]  # the notch of the L


def test_expanded_grid_keeps_world_positions():
    grid = build_voxels(box(), res=0.25, inflate=0.25)
    far = np.array([[-9.0, 7.0, 3.0], [8.0, -6.0, -4.0]])
    big = grid.expanded_to(far)
    assert big.in_bounds(big.world_to_index(far)).all()
    probe = np.array([[0.0, 0.0, 0.0], [1.6, 0.0, 0.0], [0.0, 1.2, 0.0]])
    assert (big.is_free(probe) == grid.is_free(probe)).all()


def test_build_voxels_rejects_bad_arguments():
    with pytest.raises(ValueError):
        build_voxels(box(), res=0.0, inflate=0.1)
    with pytest.raises(ValueError):
        build_voxels(box(), res=0.1, inflate=-1.0)


# ---------------------------------------------------------------- search

def _random_grid(seed: int, shape=(9, 8, 7), density=0.3) -> np.ndarray:
    return np.random.default_rng(seed).random(shape) < density


def _reference_distances(blocked: np.ndarray, source: tuple) -> np.ndarray:
    """Distances from scipy's Dijkstra on the same 26-connected graph."""
    shape = blocked.shape
    ids = np.arange(blocked.size).reshape(shape)
    rows, cols, costs = [], [], []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                if (dx, dy, dz) == (0, 0, 0):
                    continue
                src = tuple(slice(max(0, -d), s - max(0, d)) for d, s in zip((dx, dy, dz), shape))
                dst = tuple(slice(max(0, d), s - max(0, -d)) for d, s in zip((dx, dy, dz), shape))
                ok = ~blocked[src] & ~blocked[dst]
                rows.append(ids[src][ok])
                cols.append(ids[dst][ok])
                costs.append(np.full(ok.sum(), math.sqrt(dx * dx + dy * dy + dz * dz)))
    graph = coo_matrix(
        (np.concatenate(costs), (np.concatenate(rows), np.concatenate(cols))),
        shape=(blocked.size, blocked.size),
    ).tocsr()
    return scipy_dijkstra(graph, indices=ids[source]).reshape(shape)


@pytest.mark.parametrize("seed", range(5))
def test_dijkstra_and_astar_match_reference(seed):
    blocked = _random_grid(seed)
    free = np.argwhere(~blocked)
    source = tuple(free[0])
    ref = _reference_distances(blocked, source)
    flat = FlatGrid(blocked)
    dist, _ = dijkstra(flat, flat.flat(*source))
    for cell in free:
        node = flat.flat(*cell)
        expected = ref[tuple(cell)]
        if np.isinf(expected):
            assert node not in dist
        else:
            assert dist[node] == pytest.approx(expected)
    for cell in free[:: max(1, len(free) // 25)]:
        cost, path = astar(flat, flat.flat(*source), flat.flat(*cell))
        expected = ref[tuple(cell)]
        if np.isinf(expected):
            assert path is None
        else:
            assert cost == pytest.approx(expected)
            assert path[0] == flat.flat(*source) and path[-1] == flat.flat(*cell)
            assert not any(flat.blocked[n] for n in path)


def test_astar_expands_fewer_nodes_than_dijkstra():
    blocked = np.zeros((30, 30, 30), dtype=bool)
    blocked[10:20, 10:20, 10:20] = True
    flat = FlatGrid(blocked)
    s, t = flat.flat(2, 15, 15), flat.flat(27, 15, 15)
    ca, cd = {}, {}
    cost_a, _ = astar(flat, s, t, ca)
    dist, _ = dijkstra(flat, s, {t}, cd)
    assert cost_a == pytest.approx(dist[t])
    assert ca["nodes_expanded"] < cd["nodes_expanded"]


def test_line_of_sight():
    blocked = np.zeros((10, 10, 10), dtype=bool)
    blocked[5, 3:7, 3:7] = True
    flat = FlatGrid(blocked)
    pad = lambda *p: tuple(c + 1.0 for c in p)  # unpadded float coords -> padded frame
    assert not line_of_sight(flat, pad(1.5, 5.0, 5.0), pad(8.5, 5.0, 5.0))
    assert line_of_sight(flat, pad(1.5, 1.5, 1.5), pad(8.5, 1.5, 1.5))
    assert line_of_sight(flat, pad(1.5, 5.0, 5.0), pad(4.9, 5.0, 5.0))
    assert not line_of_sight(flat, pad(8.5, 5.0, 5.0), pad(1.5, 4.0, 4.0))  # reverse direction


# ---------------------------------------------------------------- metric closure

def test_metric_closure_repairs_a_broken_triangle():
    D = np.array([[0.0, 1.0, 5.0], [1.0, 0.0, 1.0], [5.0, 1.0, 0.0]])
    counters = {}
    C = metric_closure(D, counters)
    assert C[0, 2] == pytest.approx(2.0)
    assert counters["closure_updates"] == 1
    assert counters["closure_max_reduction"] == pytest.approx(3.0)
    assert max_triangle_violation(D) == pytest.approx(3.0)
    assert max_triangle_violation(C) <= 1e-12


def test_metric_closure_matches_scipy_floyd_warshall():
    from scipy.sparse.csgraph import floyd_warshall

    rng = np.random.default_rng(0)
    D = rng.uniform(1.0, 10.0, (12, 12))
    D = np.minimum(D, D.T)
    np.fill_diagonal(D, 0.0)
    assert np.allclose(metric_closure(D), floyd_warshall(D))


# ---------------------------------------------------------------- distance matrix

def test_free_space_gives_euclidean_distances():
    grid = VoxelGrid(origin=np.zeros(3), res=0.5, blocked=np.zeros((4, 4, 4), dtype=bool))
    pts = np.random.default_rng(1).uniform(-5, 5, (8, 3))
    counters = {}
    D = distance_matrix(pts, grid, counters=counters)
    expected = np.linalg.norm(pts[:, None] - pts[None], axis=2)
    assert np.allclose(D, expected)
    assert counters["searched_pairs"] == 0 and counters["los_pairs"] == 28


@pytest.mark.parametrize("method", ["astar", "dijkstra"])
def test_route_around_a_box(method):
    grid = build_voxels(box(), res=0.25, inflate=0.0)
    pts = np.array([[-3.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
    counters = {}
    D = distance_matrix(pts, grid, method=method, counters=counters)
    # Shortest path around a 2 m cube: touch two parallel edges, 2 * sqrt(2^2 + 1^2) + 2.
    shortest = 2 * math.sqrt(5.0) + 2.0
    assert shortest <= D[0, 1] <= 1.12 * shortest
    assert counters["searched_pairs"] == 1 and counters["nodes_expanded"] > 0


def test_inflation_lengthens_the_detour():
    pts = np.array([[-4.0, 0.0, 0.0], [4.0, 0.0, 0.0]])
    thin = distance_matrix(pts, build_voxels(box(), 0.25, 0.0))[0, 1]
    fat = distance_matrix(pts, build_voxels(box(), 0.25, 0.75))[0, 1]
    assert fat > thin > 8.0


@pytest.mark.parametrize("method", ["astar", "dijkstra"])
def test_matrix_is_a_metric_on_the_l_house(method):
    mesh = l_house()
    grid = build_voxels(mesh, res=0.25, inflate=0.25)
    pts = points_outside(mesh, 14, seed=3)
    D = distance_matrix(pts, grid, method=method)
    assert D.shape == (14, 14)
    assert np.allclose(D, D.T) and np.all(np.diag(D) == 0)
    assert np.all(np.isfinite(D))
    assert max_triangle_violation(D) <= 1e-9
    euclid = np.linalg.norm(pts[:, None] - pts[None], axis=2)
    assert np.all(D >= euclid - 1e-9)  # nothing beats the straight line


def test_exact_grid_distances_are_already_a_metric():
    mesh = l_house()
    grid = build_voxels(mesh, res=0.25, inflate=0.25)
    pts = points_outside(mesh, 10, seed=5)
    ca, cd = {}, {}
    Da = distance_matrix(pts, grid, method="astar", smooth=False, counters=ca)
    Dd = distance_matrix(pts, grid, method="dijkstra", smooth=False, counters=cd)
    assert np.allclose(Da, Dd)
    assert ca["closure_updates"] == 0 and cd["closure_updates"] == 0
    smooth = distance_matrix(pts, grid, method="astar", smooth=True)
    assert np.all(smooth <= Da + 1e-9)  # smoothing only shortens


def test_point_too_close_to_the_surface_is_snapped():
    grid = build_voxels(box(), res=0.25, inflate=0.5)
    pts = np.array([[1.1, 0.0, 0.0], [4.0, 0.0, 0.0]])
    counters = {}
    D = distance_matrix(pts, grid, counters=counters)
    assert counters["n_snapped"] == 1 and counters["max_snap_distance"] > 0
    assert D[0, 1] >= np.linalg.norm(pts[0] - pts[1]) - 1e-9


def test_viewpoints_with_orientation_columns_are_accepted():
    grid = build_voxels(box(), res=0.5, inflate=0.0)
    cands = np.array([[-3.0, 0.0, 0.0, 0.1, 0.2], [0.0, 3.0, 0.0, 0.3, 0.4], [3.0, 0.0, 0.0, 0.5, 0.6]])
    assert distance_matrix(cands, grid).shape == (3, 3)


def test_enclosed_point_is_reported():
    blocked = np.zeros((9, 9, 9), dtype=bool)
    blocked[2:7, 2:7, 2:7] = True
    blocked[4, 4, 4] = False  # a free pocket sealed inside the solid
    grid = VoxelGrid(origin=np.zeros(3), res=1.0, blocked=blocked)
    pts = np.array([[4.5, 4.5, 4.5], [0.5, 0.5, 0.5], [8.5, 8.5, 8.5]])
    with pytest.raises(UnreachableError, match=r"\[0"):
        distance_matrix(pts, grid)
    D = distance_matrix(pts, grid, allow_unreachable=True)
    assert np.isinf(D[0, 1]) and np.isfinite(D[1, 2])


def test_single_point_and_unknown_method():
    grid = build_voxels(box(), res=0.5, inflate=0.0)
    assert distance_matrix(np.array([[3.0, 0.0, 0.0]]), grid).tolist() == [[0.0]]
    with pytest.raises(ValueError):
        distance_matrix(np.zeros((2, 3)) + 5, grid, method="bfs")


def test_bigben_interior_clearance_and_ground_survive_expansion():
    from geometry import load_mesh

    mesh = load_mesh("data/meshes/BigBen.stl")
    grid = build_voxels(mesh, 0.5, 0.4)
    lo, hi = mesh.vertices.min(0), mesh.vertices.max(0)
    centre = (lo + hi) / 2
    probes = np.tile(centre, (10, 1))
    probes[:, 2] = np.linspace(lo[2] + 1, centre[2], 10)
    assert not grid.is_free(probes).any()
    assert grid.stats["n_solid"] > grid.stats["n_surface"]
    far = lo - [10, 10, 1]
    assert not grid.is_free(far)[0]
    assert not grid.expanded_to([far]).is_free(far)[0]
    assert grid.stats["n_inflated"] > 0


def test_subvoxel_radius_expands_obstacle_without_ground():
    bare = build_voxels(box(), 0.5, 0, ground=None)
    fat = build_voxels(box(), 0.5, 0.3, ground=None)
    assert fat.stats["n_blocked"] > bare.stats["n_blocked"]


def test_mbs_rejects_pocket_isolated_by_inflation():
    from geometry import load_mesh

    grid = build_voxels(load_mesh("data/meshes/mbs_3k.stl"), 2., 0.4)
    # Both camera positions from seed 15 were disconnected from exterior air.
    assert not grid.is_free([[-3.761, 2.266, 6.519], [-4.011, 1.513, 7.219]]).any()
    assert grid.stats["n_enclosed"] > 0


def test_open_tower_without_roof_or_base():
    tower = box((4., 4., 10.))
    tower.update_faces(abs(tower.face_normals[:, 2]) < 0.5)
    grid = build_voxels(tower, 0.25, 0.)
    assert not grid.is_free([[0, 0, 0], [0, 0, -6]]).any()
    assert grid.is_free([[3, 0, 0], [0, 0, 6]]).all()
