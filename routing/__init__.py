"""Collision-free distances between viewpoints (voxel grid, Dijkstra / A*, metric closure)."""
from .distance import UnreachableError, cache_path, distance_matrix, leg_polylines, save_distance_matrix
from .metric import max_triangle_violation, metric_closure
from .voxels import VoxelGrid, build_voxels

__all__ = [
    "UnreachableError",
    "VoxelGrid",
    "build_voxels",
    "cache_path",
    "distance_matrix",
    "leg_polylines",
    "max_triangle_violation",
    "metric_closure",
    "save_distance_matrix",
]
