"""Frozen stage interfaces shared across all five modules (PLAN.md section 3).

Every stage also accepts an optional ``counters: dict | None = None`` keyword so the
experiment runner can record language-independent work units without changing the
frozen return types.
"""
from __future__ import annotations

from typing import Any, Mapping, Protocol, runtime_checkable

import numpy as np
import scipy.sparse as sp


@runtime_checkable
class MeshProtocol(Protocol):
    """Triangle surface mesh contract passed from geometry/ to setcover/ and routing/."""

    vertices: np.ndarray  # (N, 3) float64
    faces: np.ndarray     # (M, 3) int64
    normals: np.ndarray   # (M, 3) float64 outward unit normals
    areas: np.ndarray     # (M,) float64 positive triangle areas


@runtime_checkable
class VoxelGridProtocol(Protocol):
    """Inflated occupancy grid contract produced by routing.build_voxels."""

    origin: np.ndarray
    res: float
    blocked: np.ndarray


CameraInput = Mapping[str, Any] | Any
