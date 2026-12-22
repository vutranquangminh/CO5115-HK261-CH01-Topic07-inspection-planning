"""Compare the voxel interior vote with generalized winding number on one mesh."""
from __future__ import annotations

import argparse
import math

import numpy as np

from geometry import load_mesh
from routing.voxels import _sample_triangles


def winding_inside(mesh, points: np.ndarray) -> np.ndarray:
    """Generalized winding number test, evaluated in bounded point/face blocks."""
    triangles = mesh.vertices[mesh.faces]
    points = np.asarray(points, dtype=np.float64)
    inside = np.zeros(len(points), dtype=bool)
    points_per_block = max(1, 2_000_000 // len(triangles))
    for start in range(0, len(points), points_per_block):
        block = points[start:start + points_per_block, None, :]
        a, b, c = (triangles[None, :, i, :] - block for i in range(3))
        la, lb, lc = (np.linalg.norm(v, axis=-1) for v in (a, b, c))
        num = np.einsum("pfk,pfk->pf", a, np.cross(b, c))
        den = (
            la * lb * lc
            + np.einsum("pfk,pfk->pf", a, b) * lc
            + np.einsum("pfk,pfk->pf", b, c) * la
            + np.einsum("pfk,pfk->pf", c, a) * lb
        )
        wn = 2.0 * np.arctan2(num, den).sum(axis=1) / (4.0 * math.pi)
        inside[start:start + len(block)] = wn > 0.5
    return inside


def interior_diagnostic(mesh_path: str, res: float) -> dict:
    mesh = load_mesh(mesh_path)
    vertices, faces = mesh.vertices, mesh.faces
    vmin, vmax = vertices.min(axis=0), vertices.max(axis=0)
    pad = 2
    origin = vmin - pad * res
    shape = np.floor((vmax - origin) / res).astype(np.int64) + 1 + pad
    surface = np.zeros(tuple(shape), dtype=bool)
    for points in _sample_triangles(vertices, faces, res / 2):
        idx = np.floor((points - origin) / res).astype(np.int64)
        np.clip(idx, 0, shape - 1, out=idx)
        surface[idx[:, 0], idx[:, 1], idx[:, 2]] = True

    votes = np.zeros_like(surface, dtype=np.uint8)
    for axis in range(3):
        for reverse in (False, True):
            wall = np.flip(surface, axis) if reverse else surface
            starts = wall & ~np.roll(wall, 1, axis)
            odd = np.cumsum(starts, axis=axis, dtype=np.uint8) & 1
            votes += np.flip(odd, axis) if reverse else odd

    grid_idx = np.indices(shape).reshape(3, -1).T
    centers = origin + (grid_idx + 0.5) * res
    exact_inside = winding_inside(mesh, centers).reshape(tuple(shape))
    reference_free = ~exact_inside & ~surface
    false_solid = (votes >= 4) & reference_free
    count_free = int(reference_free.sum())
    count_false = int(false_solid.sum())
    return {
        "mesh": mesh_path,
        "resolution_m": res,
        "free_centres": count_free,
        "vote_solid_false_positives": count_false,
        "free_centres_marked_solid_pct": 100.0 * count_false / count_free if count_free else 0.0,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", help="path to a triangular STL")
    parser.add_argument("--res", type=float, default=2.0)
    args = parser.parse_args()
    print(interior_diagnostic(args.mesh, args.res))


if __name__ == "__main__":
    main()
