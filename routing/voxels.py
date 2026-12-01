"""Voxel occupancy grid built from a triangle mesh, inflated by the UAV radius.

A voxel is *blocked* when the UAV centre must not be there: it lies on the surface,
inside the solid, or closer to the solid than the UAV radius.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage

SQRT2 = math.sqrt(2.0)
SQRT3 = math.sqrt(3.0)
_MAX_SAMPLES_PER_CHUNK = 2_000_000


class FlatGrid:
    """Occupancy stored as flat bytes with a one-voxel blocked border.

    The border removes every bounds check from the search loops. A cell (x, y, z) of the
    padded grid has flat index ``(x * ny + y) * nz + z``.
    """

    __slots__ = ("blocked", "nx", "ny", "nz", "nyz", "nbrs")

    def __init__(self, blocked3d: np.ndarray):
        padded = np.pad(blocked3d, 1, constant_values=True)
        self.nx, self.ny, self.nz = padded.shape
        self.nyz = self.ny * self.nz
        self.blocked = np.ascontiguousarray(padded).tobytes()
        # 26-connected moves: (flat offset, cost in voxel units).
        self.nbrs = [
            (dx * self.nyz + dy * self.nz + dz, math.sqrt(dx * dx + dy * dy + dz * dz))
            for dx in (-1, 0, 1)
            for dy in (-1, 0, 1)
            for dz in (-1, 0, 1)
            if (dx, dy, dz) != (0, 0, 0)
        ]

    def flat(self, ix: int, iy: int, iz: int) -> int:
        """Flat index of an unpadded cell."""
        return ((ix + 1) * self.ny + (iy + 1)) * self.nz + (iz + 1)

    def unflat(self, f: int) -> tuple[int, int, int]:
        """Unpadded cell of a flat index."""
        x, r = divmod(f, self.nyz)
        y, z = divmod(r, self.nz)
        return x - 1, y - 1, z - 1


@dataclass
class VoxelGrid:
    """Axis-aligned occupancy grid. Space outside the grid is free."""

    origin: np.ndarray  # world position of the min corner of cell (0, 0, 0)
    res: float  # edge length of a voxel
    blocked: np.ndarray  # bool (nx, ny, nz)
    inflate: float = 0.0
    stats: dict = field(default_factory=dict)
    _flat: FlatGrid | None = field(default=None, repr=False, compare=False)

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.blocked.shape

    @property
    def flat(self) -> FlatGrid:
        if self._flat is None:
            self._flat = FlatGrid(self.blocked)
        return self._flat

    def world_to_index(self, points: np.ndarray) -> np.ndarray:
        """Cell containing each world point, shape (n, 3). May be out of bounds."""
        p = np.atleast_2d(np.asarray(points, dtype=float))[:, :3]
        return np.floor((p - self.origin) / self.res).astype(np.int64)

    def index_to_world(self, idx: np.ndarray) -> np.ndarray:
        """World position of cell centres."""
        return self.origin + (np.asarray(idx, dtype=float) + 0.5) * self.res

    def in_bounds(self, idx: np.ndarray) -> np.ndarray:
        idx = np.atleast_2d(idx)
        return np.all((idx >= 0) & (idx < np.array(self.shape)), axis=1)

    def is_free(self, points: np.ndarray) -> np.ndarray:
        """True where the UAV centre may be placed at the given world points."""
        idx = self.world_to_index(points)
        inside = self.in_bounds(idx)
        free = np.ones(len(idx), dtype=bool)
        i = idx[inside]
        free[inside] = ~self.blocked[i[:, 0], i[:, 1], i[:, 2]]
        return free

    def expanded_to(self, points: np.ndarray, margin: int = 2) -> "VoxelGrid":
        """Grid grown (with free cells) so that every point lies ``margin`` cells inside."""
        idx = self.world_to_index(points)
        shape = np.array(self.shape)
        lo = np.minimum(idx.min(axis=0) - margin, 0)
        hi = np.maximum(idx.max(axis=0) + margin + 1, shape)
        if np.all(lo == 0) and np.all(hi == shape):
            return self
        blocked = np.zeros(tuple(hi - lo), dtype=bool)
        sx, sy, sz = -lo
        blocked[sx : sx + shape[0], sy : sy + shape[1], sz : sz + shape[2]] = self.blocked
        return VoxelGrid(
            origin=self.origin + lo * self.res,
            res=self.res,
            blocked=blocked,
            inflate=self.inflate,
            stats=dict(self.stats),
        )


def _sample_triangles(vertices: np.ndarray, faces: np.ndarray, step: float):
    """Yield point chunks covering every triangle with spacing at most ``step``.

    Each triangle gets a barycentric lattice with n = ceil(longest edge / step)
    subdivisions, so any surface point is within ``step`` of a sample.
    """
    tri = vertices[faces]  # (f, 3, 3)
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    longest = np.maximum.reduce(
        [
            np.linalg.norm(b - a, axis=1),
            np.linalg.norm(c - b, axis=1),
            np.linalg.norm(a - c, axis=1),
        ]
    )
    n_sub = np.maximum(1, np.ceil(longest / step)).astype(np.int64)
    for n in np.unique(n_sub):
        i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing="ij")
        keep = i + j <= n
        u = (i[keep] / n)[None, :, None]
        v = (j[keep] / n)[None, :, None]
        group = np.flatnonzero(n_sub == n)
        chunk = max(1, _MAX_SAMPLES_PER_CHUNK // u.shape[1])
        for start in range(0, len(group), chunk):
            g = group[start : start + chunk]
            pts = a[g, None, :] + u * (b[g] - a[g])[:, None, :] + v * (c[g] - a[g])[:, None, :]
            yield pts.reshape(-1, 3)


def build_voxels(
    mesh,
    res: float,
    inflate: float,
    *,
    conservative: bool = False,
    fill_interior: bool = True,
) -> VoxelGrid:
    """Voxelise ``mesh`` and block every cell within ``inflate`` of the solid.

    ``mesh`` is any object with ``.vertices`` (n, 3) and ``.faces`` (m, 3).

    Steps: (1) mark cells hit by surface samples spaced ``res / 2``; (2) fill the
    interior: every cell not 6-connected to the grid border through non-surface cells is
    solid; (3) block cells whose centre is within ``inflate`` of a solid cell centre
    (Euclidean distance transform).

    Clearance is measured between cell centres, so the true clearance of a free cell can
    be short by up to ``sqrt(3) * res``. ``conservative=True`` adds that slack to
    ``inflate``.

    Cost: O(A / res^2) surface samples for surface area A, plus O(N) for the fill and the
    distance transform over N = nx * ny * nz cells. Memory O(N).
    """
    if res <= 0:
        raise ValueError("res must be positive")
    if inflate < 0:
        raise ValueError("inflate must be non-negative")
    vertices = np.asarray(mesh.vertices, dtype=float)
    faces = np.asarray(mesh.faces, dtype=np.int64)
    if vertices.ndim != 2 or vertices.shape[1] != 3 or faces.ndim != 2 or faces.shape[1] != 3:
        raise ValueError("mesh needs vertices (n, 3) and triangular faces (m, 3)")

    radius = inflate + (SQRT3 * res if conservative else 0.0)
    n_pad = int(math.ceil(radius / res)) + 2
    vmin, vmax = vertices.min(axis=0), vertices.max(axis=0)
    origin = vmin - n_pad * res
    shape = np.floor((vmax - origin) / res).astype(np.int64) + 1 + n_pad

    surface = np.zeros(tuple(shape), dtype=bool)
    for pts in _sample_triangles(vertices, faces, res / 2.0):
        idx = np.floor((pts - origin) / res).astype(np.int64)
        np.clip(idx, 0, shape - 1, out=idx)
        surface[idx[:, 0], idx[:, 1], idx[:, 2]] = True

    solid = surface
    if fill_interior:
        labels, _ = ndimage.label(~surface)  # 6-connectivity
        solid = labels != labels[0, 0, 0]  # the corner cell is outside thanks to the padding

    dist = ndimage.distance_transform_edt(~solid) * res
    blocked = dist <= radius + 1e-9

    stats = {
        "shape": tuple(int(s) for s in shape),
        "n_cells": int(blocked.size),
        "n_surface": int(surface.sum()),
        "n_solid": int(solid.sum()),
        "n_blocked": int(blocked.sum()),
        "n_free": int(blocked.size - blocked.sum()),
    }
    return VoxelGrid(origin=origin, res=float(res), blocked=blocked, inflate=float(inflate), stats=stats)
