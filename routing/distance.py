"""Collision-free distance matrix between viewpoints."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import ndimage

from .metric import metric_closure
from .search import INF, astar, dijkstra, line_of_sight, reconstruct, string_pull
from .voxels import VoxelGrid


class UnreachableError(ValueError):
    """Some points cannot be connected without collision."""


def _polyline_length(pts: list) -> float:
    a = np.asarray(pts, dtype=float)
    return float(np.linalg.norm(np.diff(a, axis=0), axis=1).sum())


def _anchors(points: np.ndarray, grid: VoxelGrid, counters: dict):
    """Free position standing in for each point, and the detour it costs.

    A point in a free cell is its own anchor. A point in a blocked cell (too close to
    the surface for the UAV) is moved to the centre of the nearest free cell.
    """
    cells = grid.world_to_index(points)
    anchors = points.copy()
    hit = grid.blocked[cells[:, 0], cells[:, 1], cells[:, 2]]
    if hit.any():
        _, nearest = ndimage.distance_transform_edt(grid.blocked, return_indices=True)
        bad = cells[hit]
        cells[hit] = nearest[:, bad[:, 0], bad[:, 1], bad[:, 2]].T
        anchors[hit] = grid.index_to_world(cells[hit])
    offsets = np.linalg.norm(points - anchors, axis=1)
    counters["n_snapped"] = int(hit.sum())
    counters["max_snap_distance"] = float(offsets.max(initial=0.0))
    return anchors, cells, offsets


def distance_matrix(
    points: np.ndarray,
    voxels: VoxelGrid,
    *,
    method: str = "astar",
    smooth: bool = True,
    allow_unreachable: bool = False,
    counters: dict | None = None,
) -> np.ndarray:
    """Symmetric (k, k) matrix of collision-free flight distances, metric-closed.

    ``points`` is (k, 3) or wider; only x, y, z are read, so viewpoints (k, 5) work.

    ``method`` picks the grid search for pairs that need one:
      - ``"astar"``: one A* per pair;
      - ``"dijkstra"``: one Dijkstra per source, stopped when its targets are settled.

    ``smooth=True``: a pair in direct line of sight gets the Euclidean distance and needs
    no search; other pairs get the grid path shortened by string pulling. These lengths
    are heuristic and can break the triangle inequality, which the final closure repairs.
    ``smooth=False``: point -> cell centre -> exact grid shortest path -> cell centre ->
    point. That is already a metric, so the closure changes nothing.

    ``counters``, when given, is filled with language-independent work counts
    (nodes expanded, heap operations, sight checks, closure updates).

    Cost for k points on N free cells: O(k^2) sight checks, then up to O(k^2 N log N)
    for A* per pair or O(k N log N) for Dijkstra per source, then O(k^3) for the closure.
    """
    if method not in ("astar", "dijkstra"):
        raise ValueError(f"unknown method {method!r}")
    stats: dict = {"nodes_expanded": 0, "heap_pops": 0, "heap_pushes": 0, "los_checks": 0}
    pts = np.atleast_2d(np.asarray(points, dtype=float))[:, :3].copy()
    k = len(pts)
    grid = voxels.expanded_to(pts) if k else voxels
    flat, res = grid.flat, grid.res
    D = np.zeros((k, k))

    if k:
        anchors, cells, offsets = _anchors(pts, grid, stats)
        # Float coordinates in the padded frame used by FlatGrid (cell = floor).
        local = [tuple(row) for row in ((anchors - grid.origin) / res + 1.0).tolist()]
        nodes = [flat.flat(int(c[0]), int(c[1]), int(c[2])) for c in cells]
        to_centre = np.linalg.norm(anchors - grid.index_to_world(cells), axis=1)

    def centre(node: int) -> tuple[float, float, float]:
        x, y, z = flat.unflat(node)
        return (x + 1.5, y + 1.5, z + 1.5)

    def route_length(i: int, j: int, cost: float, path: list[int]) -> float:
        if not smooth:
            return to_centre[i] + cost * res + to_centre[j]
        poly = [local[i], *(centre(n) for n in path), local[j]]
        return _polyline_length(string_pull(flat, poly, stats)) * res

    searched = direct = 0
    for i in range(k):
        todo = []
        for j in range(i + 1, k):
            if smooth and line_of_sight(flat, local[i], local[j], stats):
                D[i, j] = np.linalg.norm(anchors[i] - anchors[j])
                direct += 1
            else:
                todo.append(j)
        if not todo:
            continue
        searched += len(todo)
        if method == "dijkstra":
            dist, parent = dijkstra(flat, nodes[i], {nodes[j] for j in todo}, stats)
            for j in todo:
                if nodes[j] in dist:
                    path = reconstruct(parent, nodes[i], nodes[j])
                    D[i, j] = route_length(i, j, dist[nodes[j]], path)
                else:
                    D[i, j] = INF
        else:
            for j in todo:
                cost, path = astar(flat, nodes[i], nodes[j], stats)
                D[i, j] = route_length(i, j, cost, path) if path is not None else INF

    if k:
        D += offsets[:, None] + offsets[None, :]
        D = np.triu(D, 1)
        D = D + D.T
    stats["los_pairs"] = direct
    stats["searched_pairs"] = searched
    stats["n_unreachable_pairs"] = int(np.isinf(D).sum() // 2)
    D = metric_closure(D, stats)

    if counters is not None:
        counters.update(stats)
    if not allow_unreachable and np.isinf(D).any():
        isolated = sorted(set(np.argwhere(np.isinf(D))[:, 0].tolist()))
        raise UnreachableError(f"no collision-free route for points {isolated}")
    return D


def cache_path(mesh_name: str, seed: int, cache_dir: str | Path = "data/cache") -> Path:
    """Shared location of a distance matrix: ``data/cache/D_<mesh>_<seed>.npy``."""
    return Path(cache_dir) / f"D_{mesh_name}_{seed}.npy"


def save_distance_matrix(D: np.ndarray, mesh_name: str, seed: int, cache_dir: str | Path = "data/cache") -> Path:
    path = cache_path(mesh_name, seed, cache_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, D)
    return path
