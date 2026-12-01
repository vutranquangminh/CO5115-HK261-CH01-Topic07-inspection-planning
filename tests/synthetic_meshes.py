"""Synthetic meshes with known answers for the routing tests."""
from __future__ import annotations

import numpy as np
import trimesh


def box(extents=(2.0, 2.0, 2.0)) -> trimesh.Trimesh:
    """Axis-aligned box centred on the origin."""
    return trimesh.creation.box(extents=extents)


def l_house() -> trimesh.Trimesh:
    """L-shaped block: a 4x2x2 wing along x and a 2x2x2 wing along y, sharing a corner."""
    wing_x = trimesh.creation.box(extents=(4.0, 2.0, 2.0))
    wing_x.apply_translation((2.0, 1.0, 1.0))  # x in [0, 4], y in [0, 2]
    wing_y = trimesh.creation.box(extents=(2.0, 2.0, 2.0))
    wing_y.apply_translation((1.0, 3.0, 1.0))  # x in [0, 2], y in [2, 4]
    return trimesh.util.concatenate([wing_x, wing_y])


def points_outside(mesh, n: int, seed: int, clearance: float = 1.0, spread: float = 3.0) -> np.ndarray:
    """Random points at least ``clearance`` away from the mesh bounding box."""
    rng = np.random.default_rng(seed)
    lo, hi = mesh.bounds
    out = []
    while len(out) < n:
        p = rng.uniform(lo - spread, hi + spread)
        if np.any(p < lo - clearance) or np.any(p > hi + clearance):
            out.append(p)
    return np.array(out)
