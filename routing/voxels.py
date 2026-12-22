"""Voxel occupancy grid built from a triangle mesh, inflated by the UAV radius.

A voxel is *blocked* when the UAV centre must not be there: it lies on the surface,
inside the solid, or closer to the solid than the UAV radius.
"""
from __future__ import annotations

import math
import warnings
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
    """Axis-aligned occupancy grid. The floor extends beyond the stored grid."""

    origin: np.ndarray  # world position of the min corner of cell (0, 0, 0)
    res: float  # edge length of a voxel
    blocked: np.ndarray  # bool (nx, ny, nz)
    inflate: float = 0.0
    stats: dict = field(default_factory=dict)
    floor: float | None = None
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
        if self.floor is not None:
            free &= self.origin[2] + idx[:, 2] * self.res >= self.floor - 1e-9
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
        if self.floor is not None:
            z = self.origin[2] + np.arange(lo[2], hi[2]) * self.res
            blocked[:, :, z < self.floor - 1e-9] = True
        return VoxelGrid(
            floor=self.floor,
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


def interior_mask(surface: np.ndarray) -> np.ndarray:
    """Vote by parity of contiguous surface runs along six axial rays, O(N).

    Four odd votes tolerate an open roof and base. Preserve closed components
    even if sampling merges adjacent walls. This is a heuristic for open meshes.
    """
    votes = np.zeros_like(surface, dtype=np.uint8)
    for axis in range(3):
        for reverse in (False, True):
            wall = np.flip(surface, axis) if reverse else surface
            starts = wall & ~np.roll(wall, 1, axis)
            odd = np.cumsum(starts, axis=axis, dtype=np.uint8) & 1
            votes += np.flip(odd, axis) if reverse else odd
    return ndimage.binary_fill_holes(surface) | (votes >= 4)


def build_voxels(
    mesh,
    res: float,
    inflate: float,
    *,
    conservative: bool = False,
    fill_interior: bool = True,
    ground: float | str | None = "auto",
) -> VoxelGrid:
    """Voxelise ``mesh`` and block every cell within ``inflate`` of the solid.

    ``mesh`` is any object with ``.vertices`` (n, 3) and ``.faces`` (m, 3).

    Surface samples are spaced res/2. Six-ray voting supplements closed
    component filling. Positive radii include half a cell diagonal (a full
    diagonal in conservative mode). The default floor is the lowest vertex.
    Set ground=None for an isolated object without a ground plane.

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

    radius = inflate
    if inflate > 0 or conservative:
        radius += SQRT3 * res * (1.0 if conservative else 0.5)
    if 0 < inflate < res:
        warnings.warn("UAV radius below voxel resolution, using discretisation margin", stacklevel=2)
    n_pad = int(math.ceil(radius / res)) + 2
    vmin, vmax = vertices.min(axis=0), vertices.max(axis=0)
    origin = vmin - n_pad * res
    shape = np.floor((vmax - origin) / res).astype(np.int64) + 1 + n_pad

    surface = np.zeros(tuple(shape), dtype=bool)
    for pts in _sample_triangles(vertices, faces, res / 2.0):
        idx = np.floor((pts - origin) / res).astype(np.int64)
        np.clip(idx, 0, shape - 1, out=idx)
        surface[idx[:, 0], idx[:, 1], idx[:, 2]] = True

    solid = interior_mask(surface) if fill_interior else surface
    if fill_interior and solid.sum() <= 1.01 * surface.sum():
        warnings.warn("Little interior detected, check mesh openings and resolution", stacklevel=2)

    dist = ndimage.distance_transform_edt(~solid) * res
    blocked = dist <= radius + 1e-9

    inflated = int(blocked.sum() - solid.sum())
    if ground == "auto":
        ground = vmin[2]
    floor = None if ground is None else float(ground) + inflate
    if floor is not None:
        blocked[:, :, origin[2] + np.arange(shape[2]) * res < floor - 1e-9] = True

    # Inflation can seal a previously accessible cavity. Match the search
    # graph's 26 neighbours when determining reachability from exterior air.
    before_fill = int(blocked.sum())
    if fill_interior:
        blocked = ndimage.binary_fill_holes(blocked, structure=np.ones((3, 3, 3), bool))

    stats = {
        "n_enclosed": int(blocked.sum()) - before_fill,
        "n_inflated": inflated,
        "shape": tuple(int(s) for s in shape),
        "n_cells": int(blocked.size),
        "n_surface": int(surface.sum()),
        "n_solid": int(solid.sum()),
        "n_blocked": int(blocked.sum()),
        "n_free": int(blocked.size - blocked.sum()),
    }
    return VoxelGrid(origin=origin, res=float(res), blocked=blocked, inflate=float(inflate), stats=stats, floor=floor)
