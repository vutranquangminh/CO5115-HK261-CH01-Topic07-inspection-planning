"""Triangle mesh representation, file loaders, synthetic benchmarks, and QEM decimation.

Algorithms written here:
  - ASCII/binary STL and Wavefront OBJ parsers with topological vertex welding.
  - Watertight procedural benchmark structures (box, cylinder, L-building, U-building, bridge).
  - Garland-Heckbert Quadric Error Metric (QEM) edge-collapse simplification using a lazy
    binary min-heap: O((|V| + |E|) log |E|) build and O(K * d_max * log |E|) for K collapses
    with bounded vertex degree d_max; O(|V| + |F|) memory. Large raw meshes (> 15,000 faces)
    use a Rossignac-Borrel quadric vertex-clustering pre-pass in O(|F|) before QEM refinement.
"""
from __future__ import annotations

import heapq
import math
import struct
from dataclasses import dataclass
from pathlib import Path

import numpy as np

_DEGENERATE_AREA = 1e-12


@dataclass
class Mesh:
    """Indexed triangle mesh matching PLAN.md section 3 (.vertices, .faces, .normals, .areas)."""

    vertices: np.ndarray   # (N, 3) float64
    faces: np.ndarray      # (M, 3) int64
    normals: np.ndarray    # (M, 3) float64 unit outward normals
    areas: np.ndarray      # (M,) float64 triangle areas
    centroids: np.ndarray  # (M, 3) float64 triangle centroids
    bounds: np.ndarray     # (2, 3) float64 [min_xyz, max_xyz]
    name: str = ""

    @classmethod
    def from_indexed(
        cls,
        vertices: np.ndarray,
        faces: np.ndarray,
        *,
        name: str = "",
        weld: bool = True,
    ) -> "Mesh":
        v = np.asarray(vertices, dtype=np.float64)
        f = np.asarray(faces, dtype=np.int64)
        if v.ndim != 2 or v.shape[1] != 3 or f.ndim != 2 or f.shape[1] != 3 or len(f) == 0:
            raise ValueError("Mesh requires vertices (N, 3) and non-empty triangular faces (M, 3)")

        if weld:
            v, f = _weld_vertices(v, f)

        # Drop degenerate indices where two corners collapsed to the same vertex
        non_deg = (f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 2] != f[:, 0])
        f = f[non_deg]
        if len(f) == 0:
            raise ValueError("all faces are degenerate after vertex welding")

        tris = v[f]
        cross = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
        dbl_area = np.linalg.norm(cross, axis=1)
        valid = dbl_area > 2.0 * _DEGENERATE_AREA
        if not np.any(valid):
            raise ValueError("mesh contains zero positive-area triangles")

        f = f[valid]
        cross = cross[valid]
        dbl_area = dbl_area[valid]
        keep = _coincident_face_mask(f, cross)
        f = f[keep]
        cross = cross[keep]
        dbl_area = dbl_area[keep]
        v, f = _compact_vertices(v, f)

        tris = v[f]
        normals = cross / dbl_area[:, None]
        areas = 0.5 * dbl_area
        centroids = tris.mean(axis=1)
        bounds = np.vstack([v.min(axis=0), v.max(axis=0)])
        return cls(
            vertices=v,
            faces=f,
            normals=normals,
            areas=areas,
            centroids=centroids,
            bounds=bounds,
            name=name,
        )


def _coincident_face_mask(faces: np.ndarray, cross: np.ndarray) -> np.ndarray:
    """Keep mask that removes faces sharing the same three vertices.

    A pair with opposite orientations is a double-sided membrane inside the solid (``mbs_3k.stl`` has 25):
    both faces go, because neither is a surface a camera can see and the pair adds zero winding number.
    Extra copies with the same orientation are dropped so the area is counted once.
    """
    keys = np.sort(faces, axis=1)
    _, inverse, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    keep = np.ones(len(faces), dtype=bool)
    for group in np.flatnonzero(counts > 1):
        idx = np.flatnonzero(inverse == group)
        same_as_first = cross[idx] @ cross[idx[0]] > 0.0
        pos, neg = idx[same_as_first], idx[~same_as_first]
        paired = min(len(pos), len(neg))
        keep[pos[:paired]] = False
        keep[neg[:paired]] = False
        keep[pos[paired:][1:]] = False
        keep[neg[paired:][1:]] = False
    return keep


def _compact_vertices(vertices: np.ndarray, faces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    used = np.unique(faces.ravel())
    remap = np.full(len(vertices), -1, dtype=np.int64)
    remap[used] = np.arange(len(used), dtype=np.int64)
    return vertices[used], remap[faces]


def _weld_vertices(vertices: np.ndarray, faces: np.ndarray, rel_tol: float = 1e-7) -> tuple[np.ndarray, np.ndarray]:
    span = float(np.linalg.norm(vertices.max(axis=0) - vertices.min(axis=0)))
    tol = max(1e-11, rel_tol * max(1.0, span))
    keys = np.round(vertices / tol).astype(np.int64)
    _, first_idx, inverse = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    # Preserve deterministic vertex order
    order = np.argsort(first_idx)
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    welded_v = vertices[first_idx[order]]
    welded_f = rank[inverse[faces]]
    return welded_v, welded_f


# ---------------------------------------------------------------------------
# File readers and writers (.stl ASCII/binary, .obj)
# ---------------------------------------------------------------------------

def _read_stl(path: Path) -> tuple[np.ndarray, np.ndarray]:
    raw = path.read_bytes()
    if len(raw) < 84:
        return _read_ascii_stl(raw.decode("utf-8", errors="ignore"))

    n_tri = struct.unpack("<I", raw[80:84])[0]
    expected_bytes = 84 + 50 * n_tri
    # Binary STL matches exact triangle byte length and does not start with "solid " + newline
    is_ascii_header = raw[:5].lower() == b"solid" and b"facet" in raw[:512].lower()
    if expected_bytes == len(raw) and not is_ascii_header:
        dtype = np.dtype(
            [
                ("normal", "<f4", (3,)),
                ("v", "<f4", (3, 3)),
                ("attr", "<u2"),
            ]
        )
        arr = np.frombuffer(raw, dtype=dtype, offset=84, count=n_tri)
        verts = arr["v"].astype(np.float64).reshape(-1, 3)
        faces = np.arange(3 * n_tri, dtype=np.int64).reshape(-1, 3)
        return verts, faces
    return _read_ascii_stl(raw.decode("utf-8", errors="ignore"))


def _read_ascii_stl(text: str) -> tuple[np.ndarray, np.ndarray]:
    verts = []
    for line in text.splitlines():
        s = line.lstrip()
        if s.startswith("vertex"):
            parts = s.split()
            verts.append((float(parts[1]), float(parts[2]), float(parts[3])))
    if not verts or len(verts) % 3 != 0:
        raise ValueError("invalid ASCII STL: vertex count is empty or not divisible by 3")
    v = np.asarray(verts, dtype=np.float64)
    f = np.arange(len(v), dtype=np.int64).reshape(-1, 3)
    return v, f


def _read_obj(path: Path) -> tuple[np.ndarray, np.ndarray]:
    verts: list[tuple[float, float, float]] = []
    faces: list[tuple[int, int, int]] = []
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("v "):
                parts = s.split()
                verts.append((float(parts[1]), float(parts[2]), float(parts[3])))
            elif s.startswith("f "):
                parts = s.split()[1:]
                idx = []
                for tok in parts:
                    vi = int(tok.split("/")[0])
                    idx.append(vi - 1 if vi > 0 else len(verts) + vi)
                for k in range(1, len(idx) - 1):
                    faces.append((idx[0], idx[k], idx[k + 1]))
    if not verts or not faces:
        raise ValueError(f"OBJ file {path} contains no geometry")
    return np.asarray(verts, dtype=np.float64), np.asarray(faces, dtype=np.int64)


def write_binary_stl(mesh: Mesh, path: str | Path) -> Path:
    """Write a Mesh to compact binary STL."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    n_tri = len(mesh.faces)
    dtype = np.dtype([("normal", "<f4", (3,)), ("v", "<f4", (3, 3)), ("attr", "<u2")])
    records = np.zeros(n_tri, dtype=dtype)
    records["normal"] = mesh.normals.astype("<f4")
    records["v"] = mesh.vertices[mesh.faces].astype("<f4")
    header = b"CO5115-Topic07 binary STL".ljust(80, b"\x00")
    with out.open("wb") as fh:
        fh.write(header)
        fh.write(struct.pack("<I", n_tri))
        fh.write(records.tobytes())
    return out


# ---------------------------------------------------------------------------
# Procedural watertight benchmark meshes
# ---------------------------------------------------------------------------

def _subdivide_once(v: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Midpoint loop subdivision (1 triangle -> 4 coplanar triangles)."""
    edge_mid: dict[tuple[int, int], int] = {}
    verts = v.tolist()

    def midpoint(i: int, j: int) -> int:
        key = (i, j) if i < j else (j, i)
        if key not in edge_mid:
            edge_mid[key] = len(verts)
            verts.append((0.5 * (v[i] + v[j])).tolist())
        return edge_mid[key]

    new_faces = []
    for a, b, c in f:
        ab = midpoint(int(a), int(b))
        bc = midpoint(int(b), int(c))
        ca = midpoint(int(c), int(a))
        new_faces.extend([(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)])
    return np.asarray(verts, dtype=np.float64), np.asarray(new_faces, dtype=np.int64)


def _make_box(extents: tuple[float, float, float] = (2.0, 2.0, 2.0), center=(0.0, 0.0, 0.0), subdiv: int = 0) -> tuple[np.ndarray, np.ndarray]:
    hx, hy, hz = 0.5 * extents[0], 0.5 * extents[1], 0.5 * extents[2]
    cx, cy, cz = center
    v = np.array(
        [
            [cx - hx, cy - hy, cz - hz],
            [cx + hx, cy - hy, cz - hz],
            [cx + hx, cy + hy, cz - hz],
            [cx - hx, cy + hy, cz - hz],
            [cx - hx, cy - hy, cz + hz],
            [cx + hx, cy - hy, cz + hz],
            [cx + hx, cy + hy, cz + hz],
            [cx - hx, cy + hy, cz + hz],
        ],
        dtype=np.float64,
    )
    # Counter-clockwise seen from outside on all 6 faces
    f = np.array(
        [
            [0, 2, 1], [0, 3, 2],  # -Z bottom
            [4, 5, 6], [4, 6, 7],  # +Z top
            [0, 1, 5], [0, 5, 4],  # -Y front
            [2, 3, 7], [2, 7, 6],  # +Y back
            [1, 2, 6], [1, 6, 5],  # +X right
            [3, 0, 4], [3, 4, 7],  # -X left
        ],
        dtype=np.int64,
    )
    for _ in range(subdiv):
        v, f = _subdivide_once(v, f)
    return v, f


def _make_cylinder(radius: float = 3.0, height: float = 8.0, n_ang: int = 24, n_z: int = 4, n_rad: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Watertight capped cylinder centred at origin, z in [-height/2, height/2]."""
    verts: list[tuple[float, float, float]] = []
    faces: list[tuple[int, int, int]] = []
    angles = np.linspace(0.0, 2.0 * math.pi, n_ang, endpoint=False)
    zs = np.linspace(-0.5 * height, 0.5 * height, n_z + 1)

    # Lateral grid: (n_z + 1) rings of n_ang vertices
    for z in zs:
        for th in angles:
            verts.append((radius * math.cos(th), radius * math.sin(th), float(z)))

    for iz in range(n_z):
        for ia in range(n_ang):
            jn = (ia + 1) % n_ang
            p00 = iz * n_ang + ia
            p10 = iz * n_ang + jn
            p01 = (iz + 1) * n_ang + ia
            p11 = (iz + 1) * n_ang + jn
            faces.append((p00, p10, p11))
            faces.append((p00, p11, p01))

    # Top and bottom caps with radial rings
    for sign, rim_ring in ((1.0, n_z), (-1.0, 0)):
        z_cap = sign * 0.5 * height
        center_idx = len(verts)
        verts.append((0.0, 0.0, z_cap))
        prev_ring = [rim_ring * n_ang + ia for ia in range(n_ang)]
        for ir in range(n_rad - 1, 0, -1):
            r_curr = radius * ir / n_rad
            curr_ring = []
            for th in angles:
                curr_ring.append(len(verts))
                verts.append((r_curr * math.cos(th), r_curr * math.sin(th), z_cap))
            for ia in range(n_ang):
                jn = (ia + 1) % n_ang
                if sign > 0:
                    faces.append((curr_ring[ia], prev_ring[ia], prev_ring[jn]))
                    faces.append((curr_ring[ia], prev_ring[jn], curr_ring[jn]))
                else:
                    faces.append((curr_ring[ia], prev_ring[jn], prev_ring[ia]))
                    faces.append((curr_ring[ia], curr_ring[jn], prev_ring[jn]))
            prev_ring = curr_ring
        for ia in range(n_ang):
            jn = (ia + 1) % n_ang
            if sign > 0:
                faces.append((center_idx, prev_ring[ia], prev_ring[jn]))
            else:
                faces.append((center_idx, prev_ring[jn], prev_ring[ia]))

    return np.asarray(verts, dtype=np.float64), np.asarray(faces, dtype=np.int64)


def _extrude_grid_solid(mask: np.ndarray, cell: float, z_levels: tuple[float, ...]) -> tuple[np.ndarray, np.ndarray]:
    """Build a watertight 3D solid from a 2D boolean footprint grid (nx, ny) and z levels."""
    nx, ny = mask.shape
    tris: list[list[tuple[float, float, float]]] = []
    z_bot, z_top = float(z_levels[0]), float(z_levels[-1])

    def quad(p0, p1, p2, p3):
        tris.append([p0, p1, p2])
        tris.append([p0, p2, p3])

    for ix in range(nx):
        for iy in range(ny):
            if not mask[ix, iy]:
                continue
            x0, x1 = ix * cell, (ix + 1) * cell
            y0, y1 = iy * cell, (iy + 1) * cell
            # Top roof (+Z) and bottom floor (-Z)
            quad((x0, y0, z_top), (x1, y0, z_top), (x1, y1, z_top), (x0, y1, z_top))
            quad((x0, y0, z_bot), (x0, y1, z_bot), (x1, y1, z_bot), (x1, y0, z_bot))

            # Exterior vertical walls wherever neighbour is empty
            if iy == 0 or not mask[ix, iy - 1]:  # -Y wall
                for za, zb in zip(z_levels[:-1], z_levels[1:]):
                    quad((x0, y0, za), (x1, y0, za), (x1, y0, zb), (x0, y0, zb))
            if iy == ny - 1 or not mask[ix, iy + 1]:  # +Y wall
                for za, zb in zip(z_levels[:-1], z_levels[1:]):
                    quad((x1, y1, za), (x0, y1, za), (x0, y1, zb), (x1, y1, zb))
            if ix == 0 or not mask[ix - 1, iy]:  # -X wall
                for za, zb in zip(z_levels[:-1], z_levels[1:]):
                    quad((x0, y1, za), (x0, y0, za), (x0, y0, zb), (x0, y1, zb))
            if ix == nx - 1 or not mask[ix + 1, iy]:  # +X wall
                for za, zb in zip(z_levels[:-1], z_levels[1:]):
                    quad((x1, y0, za), (x1, y1, za), (x1, y1, zb), (x1, y0, zb))

    arr = np.asarray(tris, dtype=np.float64).reshape(-1, 3)
    faces = np.arange(len(arr), dtype=np.int64).reshape(-1, 3)
    return arr, faces


def _make_l_building() -> tuple[np.ndarray, np.ndarray]:
    # 20 x 20 m footprint, 2.5 m grid -> 8 x 8 cells; height 10 m
    mask = np.zeros((8, 8), dtype=bool)
    mask[:, :4] = True
    mask[:4, :] = True
    return _extrude_grid_solid(mask, cell=2.5, z_levels=(0.0, 2.5, 5.0, 7.5, 10.0))


def _make_u_building() -> tuple[np.ndarray, np.ndarray]:
    # 25 x 20 m U-shaped courtyard building, 2.5 m grid -> 10 x 8 cells; height 10 m
    mask = np.ones((10, 8), dtype=bool)
    mask[3:7, 3:8] = False
    return _extrude_grid_solid(mask, cell=2.5, z_levels=(0.0, 2.5, 5.0, 7.5, 10.0))


def _make_bridge() -> tuple[np.ndarray, np.ndarray]:
    """Two-pier deck bridge (24 m span x 6 m width x 9 m height), watertight voxel union."""
    # 3D occupancy grid (12 x 3 x 5) with 2 m x 2 m x 1.8 m cells -> watertight surface
    occ = np.zeros((12, 3, 5), dtype=bool)
    occ[:, :, 3] = True          # main deck
    occ[2:4, :, 0:3] = True      # left pier
    occ[8:10, :, 0:3] = True     # right pier
    occ[:, 0, 4] = False
    dx, dy, dz = 2.0, 2.0, 1.8
    tris: list[list[tuple[float, float, float]]] = []

    def quad(p0, p1, p2, p3):
        tris.append([p0, p1, p2])
        tris.append([p0, p2, p3])

    nx, ny, nz = occ.shape
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                if not occ[ix, iy, iz]:
                    continue
                x0, x1 = (ix - 6) * dx, (ix - 5) * dx
                y0, y1 = (iy - 1.5) * dy, (iy - 0.5) * dy
                z0, z1 = iz * dz, (iz + 1) * dz
                if iz == nz - 1 or not occ[ix, iy, iz + 1]:
                    quad((x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1))
                if iz == 0 or not occ[ix, iy, iz - 1]:
                    quad((x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0))
                if iy == 0 or not occ[ix, iy - 1, iz]:
                    quad((x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1))
                if iy == ny - 1 or not occ[ix, iy + 1, iz]:
                    quad((x1, y1, z0), (x0, y1, z0), (x0, y1, z1), (x1, y1, z1))
                if ix == 0 or not occ[ix - 1, iy, iz]:
                    quad((x0, y1, z0), (x0, y0, z0), (x0, y0, z1), (x0, y1, z1))
                if ix == nx - 1 or not occ[ix + 1, iy, iz]:
                    quad((x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1))

    v = np.asarray(tris, dtype=np.float64).reshape(-1, 3)
    f = np.arange(len(v), dtype=np.int64).reshape(-1, 3)
    return _subdivide_once(v, f)


BUILTIN_MESHES = {
    "box": lambda: _make_box((2.0, 2.0, 2.0), subdiv=0),
    "box_fine": lambda: _make_box((4.0, 3.0, 2.0), subdiv=3),
    "cylinder": lambda: _make_cylinder(radius=3.0, height=8.0, n_ang=24, n_z=4, n_rad=2),
    "cylinder_fine": lambda: _make_cylinder(radius=3.0, height=8.0, n_ang=48, n_z=8, n_rad=3),
    "l_building": _make_l_building,
    "u_building": _make_u_building,
    "bridge": _make_bridge,
}

BENCHMARK_ALIASES = {
    "big_ben": "data/meshes/BigBen.stl",
    "bigben": "data/meshes/BigBen.stl",
    "solar_plant": "data/meshes/solarPlant.stl",
    "solarplant": "data/meshes/solarPlant.stl",
    "hoa_hakanaia": "data/meshes/hoa_hakanaia.stl",
    "moai": "data/meshes/hoa_hakanaia.stl",
    "mbs": "data/meshes/mbs_3k.stl",
}


# ---------------------------------------------------------------------------
# Quadric Error Metric (QEM) mesh simplification (Garland & Heckbert, 1997)
# ---------------------------------------------------------------------------

def _vertex_cluster_prepass(mesh: Mesh, target_faces: int) -> Mesh:
    """Fast O(|F|) Rossignac-Borrel quadric vertex clustering for very large meshes."""
    v, f = mesh.vertices, mesh.faces
    extents = np.maximum(mesh.bounds[1] - mesh.bounds[0], 1e-6)
    # Estimate grid resolution so surviving triangles stay comfortably above target_faces
    volume_scale = float(np.prod(extents)) ** (1.0 / 3.0)
    n_cells = max(8, int(round(math.sqrt(max(target_faces, 100) * 1.8))))
    step = volume_scale / n_cells

    # Compute area-weighted vertex positions per cell
    cell_idx = np.floor((v - mesh.bounds[0]) / step).astype(np.int64)
    _, inv = np.unique(cell_idx, axis=0, return_inverse=True)
    n_clusters = int(inv.max()) + 1

    weights = np.zeros(len(v), dtype=np.float64)
    np.add.at(weights, f[:, 0], mesh.areas)
    np.add.at(weights, f[:, 1], mesh.areas)
    np.add.at(weights, f[:, 2], mesh.areas)
    weights = np.maximum(weights, 1e-12)

    cluster_w = np.zeros(n_clusters, dtype=np.float64)
    cluster_pos = np.zeros((n_clusters, 3), dtype=np.float64)
    np.add.at(cluster_w, inv, weights)
    np.add.at(cluster_pos, inv, v * weights[:, None])
    cluster_pos /= cluster_w[:, None]

    new_f = inv[f]
    return Mesh.from_indexed(cluster_pos, new_f, name=mesh.name, weld=True)


def _compute_quadrics(v: np.ndarray, f: np.ndarray, normals: np.ndarray, areas: np.ndarray) -> np.ndarray:
    """Initial 4x4 error quadrics Q_i for every vertex, including boundary preservation."""
    n_verts = len(v)
    d = -np.einsum("ij,ij->i", normals, v[f[:, 0]])
    planes = np.column_stack([normals, d])  # (M, 4)
    face_q = areas[:, None, None] * (planes[:, :, None] * planes[:, None, :])  # (M, 4, 4)

    Q = np.zeros((n_verts, 4, 4), dtype=np.float64)
    for corner in range(3):
        np.add.at(Q, f[:, corner], face_q)

    # Boundary half-edges: add perpendicular plane quadric so open rims do not collapse inward
    edge_counts: dict[tuple[int, int], list[tuple[int, int, int]]] = {}
    for fi, (a, b, c) in enumerate(f):
        for u, w in ((int(a), int(b)), (int(b), int(c)), (int(c), int(a))):
            key = (u, w) if u < w else (w, u)
            edge_counts.setdefault(key, []).append((fi, u, w))

    for items in edge_counts.values():
        if len(items) == 1:
            fi, u, w = items[0]
            edge_vec = v[w] - v[u]
            length_sq = float(np.dot(edge_vec, edge_vec))
            bnd_n = np.cross(edge_vec, normals[fi])
            bn_norm = float(np.linalg.norm(bnd_n))
            if bn_norm > 1e-12:
                bnd_n /= bn_norm
                p = np.array([bnd_n[0], bnd_n[1], bnd_n[2], -float(np.dot(bnd_n, v[u]))])
                qb = 50.0 * length_sq * np.outer(p, p)
                Q[u] += qb
                Q[w] += qb
    return Q


def _quadric_eval(q: np.ndarray, x: float, y: float, z: float) -> float:
    return (
        q[0, 0] * x * x
        + q[1, 1] * y * y
        + q[2, 2] * z * z
        + 2.0 * (q[0, 1] * x * y + q[0, 2] * x * z + q[1, 2] * y * z)
        + 2.0 * (q[0, 3] * x + q[1, 3] * y + q[2, 3] * z)
        + q[3, 3]
    )


def _optimal_collapse_target(
    q_sum: np.ndarray,
    vi: np.ndarray,
    vj: np.ndarray,
) -> tuple[float, tuple[float, float, float]]:
    """Return (error_cost, best_xyz) for collapsing edge (vi, vj) under symmetric 4x4 q_sum."""
    xi, yi, zi = float(vi[0]), float(vi[1]), float(vi[2])
    xj, yj, zj = float(vj[0]), float(vj[1]), float(vj[2])
    xm, ym, zm = 0.5 * (xi + xj), 0.5 * (yi + yj), 0.5 * (zi + zj)

    best_pos = (xm, ym, zm)
    best_cost = _quadric_eval(q_sum, xm, ym, zm)
    for px, py, pz in ((xi, yi, zi), (xj, yj, zj)):
        c = _quadric_eval(q_sum, px, py, pz)
        if c < best_cost:
            best_cost = c
            best_pos = (px, py, pz)

    # Closed-form 3x3 symmetric Cramer solve: A * x = -b
    a00, a01, a02 = float(q_sum[0, 0]), float(q_sum[0, 1]), float(q_sum[0, 2])
    a11, a12, a22 = float(q_sum[1, 1]), float(q_sum[1, 2]), float(q_sum[2, 2])
    c00 = a11 * a22 - a12 * a12
    c01 = a02 * a12 - a01 * a22
    c02 = a01 * a12 - a02 * a11
    det = a00 * c00 + a01 * c01 + a02 * c02
    if abs(det) > 1e-9:
        inv_det = 1.0 / det
        c11 = a00 * a22 - a02 * a02
        c12 = a01 * a02 - a00 * a12
        c22 = a00 * a11 - a01 * a01
        b0, b1, b2 = -float(q_sum[0, 3]), -float(q_sum[1, 3]), -float(q_sum[2, 3])
        sx = (c00 * b0 + c01 * b1 + c02 * b2) * inv_det
        sy = (c01 * b0 + c11 * b1 + c12 * b2) * inv_det
        sz = (c02 * b0 + c12 * b1 + c22 * b2) * inv_det
        dx, dy, dz = sx - xm, sy - ym, sz - zm
        ex, ey, ez = xj - xi, yj - yi, zj - zi
        if dx * dx + dy * dy + dz * dz <= 2.25 * (ex * ex + ey * ey + ez * ez) + 1e-18:
            cs = _quadric_eval(q_sum, sx, sy, sz)
            if cs < best_cost:
                best_cost = cs
                best_pos = (sx, sy, sz)

    return max(0.0, best_cost), best_pos


def simplify_mesh(mesh: Mesh, target_faces: int, *, counters: dict | None = None) -> Mesh:
    """Simplify ``mesh`` to at most ``target_faces`` triangles via Garland-Heckbert QEM.

    Time complexity: O((|V| + |E|) log |E| + C * d_max * log |E|) for C collapses and
    max vertex degree d_max. Space complexity: O(|V| + |F|).
    """
    if target_faces <= 0:
        raise ValueError(f"target_faces must be positive, got {target_faces}")
    if len(mesh.faces) <= target_faces:
        if counters is not None:
            counters["collapses"] = 0
            counters["heap_pops"] = 0
            counters["faces_in"] = len(mesh.faces)
            counters["faces_out"] = len(mesh.faces)
        return mesh

    faces_in = len(mesh.faces)
    work = mesh
    if len(work.faces) > max(15_000, target_faces * 8):
        work = _vertex_cluster_prepass(work, max(target_faces * 4, 4_000))
        if len(work.faces) <= target_faces:
            if counters is not None:
                counters["collapses"] = faces_in - len(work.faces)
                counters["heap_pops"] = 0
                counters["faces_in"] = faces_in
                counters["faces_out"] = len(work.faces)
            return work

    v = work.vertices.copy()
    f = work.faces.copy()
    face_normals = work.normals.copy()
    Q = _compute_quadrics(v, f, face_normals, work.areas)

    n_verts = len(v)
    n_faces = len(f)
    vert_alive = np.ones(n_verts, dtype=bool)
    face_alive = np.ones(n_faces, dtype=bool)
    version = np.zeros(n_verts, dtype=np.int64)

    vert_faces: list[set[int]] = [set() for _ in range(n_verts)]
    for fi, (a, b, c) in enumerate(f):
        vert_faces[int(a)].add(fi)
        vert_faces[int(b)].add(fi)
        vert_faces[int(c)].add(fi)

    def neighbors_of(u: int) -> set[int]:
        nbrs: set[int] = set()
        for fi in vert_faces[u]:
            if face_alive[fi]:
                a, b, c = f[fi]
                if a != u:
                    nbrs.add(int(a))
                if b != u:
                    nbrs.add(int(b))
                if c != u:
                    nbrs.add(int(c))
        return nbrs

    active_faces = n_faces
    total_collapses = 0
    total_pops = 0

    for min_cos_normal in (0.2, -0.5):
        if active_faces <= target_faces:
            break
        heap: list[tuple[float, int, int, int, int, np.ndarray]] = []
        seen_edges: set[tuple[int, int]] = set()
        for u in range(n_verts):
            if not vert_alive[u]:
                continue
            for w in neighbors_of(u):
                if u < w and (u, w) not in seen_edges:
                    seen_edges.add((u, w))
                    cost, pos = _optimal_collapse_target(Q[u] + Q[w], v[u], v[w])
                    heapq.heappush(heap, (cost, int(version[u]), int(version[w]), u, w, pos))

        while heap and active_faces > target_faces:
            cost, ver_i, ver_j, i, j, pos = heapq.heappop(heap)
            total_pops += 1
            if not (vert_alive[i] and vert_alive[j]) or i == j:
                continue
            if ver_i != version[i] or ver_j != version[j]:
                continue

            inc_i = {fi for fi in vert_faces[i] if face_alive[fi]}
            inc_j = {fi for fi in vert_faces[j] if face_alive[fi]}
            shared = inc_i & inc_j
            if not shared:
                continue
            affected = (inc_i | inc_j) - shared

            # Reject collapses that invert or crush adjacent triangles
            flipped = False
            px, py, pz = pos
            new_normals: dict[int, tuple[float, float, float]] = {}
            for fi in affected:
                a, b, c = int(f[fi, 0]), int(f[fi, 1]), int(f[fi, 2])
                if (a == i or a == j) + (b == i or b == j) + (c == i or c == j) > 1:
                    flipped = True
                    break
                ax, ay, az = (px, py, pz) if (a == i or a == j) else (float(v[a, 0]), float(v[a, 1]), float(v[a, 2]))
                bx, by, bz = (px, py, pz) if (b == i or b == j) else (float(v[b, 0]), float(v[b, 1]), float(v[b, 2]))
                cx, cy, cz = (px, py, pz) if (c == i or c == j) else (float(v[c, 0]), float(v[c, 1]), float(v[c, 2]))
                ux, uy, uz = bx - ax, by - ay, bz - az
                wx, wy, wz = cx - ax, cy - ay, cz - az
                crx = uy * wz - uz * wy
                cry = uz * wx - ux * wz
                crz = ux * wy - uy * wx
                norm_cr = math.sqrt(crx * crx + cry * cry + crz * crz)
                if norm_cr <= 2.0 * _DEGENERATE_AREA:
                    flipped = True
                    break
                inv_n = 1.0 / norm_cr
                nnx, nny, nnz = crx * inv_n, cry * inv_n, crz * inv_n
                fn = face_normals[fi]
                if nnx * float(fn[0]) + nny * float(fn[1]) + nnz * float(fn[2]) < min_cos_normal:
                    flipped = True
                    break
                new_normals[fi] = (nnx, nny, nnz)

            if flipped:
                continue

            # Commit collapse j -> i at pos
            v[i, 0], v[i, 1], v[i, 2] = px, py, pz
            Q[i] = Q[i] + Q[j]
            vert_alive[j] = False
            version[i] += 1
            total_collapses += 1

            for fi in shared:
                face_alive[fi] = False
                active_faces -= 1

            for fi in inc_j - shared:
                for k in range(3):
                    if f[fi, k] == j:
                        f[fi, k] = i
                vert_faces[i].add(fi)
            vert_faces[j].clear()

            for fi, nn in new_normals.items():
                face_normals[fi] = nn

            for w in neighbors_of(i):
                a, b = (i, w) if i < w else (w, i)
                c_val, p_val = _optimal_collapse_target(Q[a] + Q[b], v[a], v[b])
                heapq.heappush(heap, (c_val, int(version[a]), int(version[b]), a, b, p_val))

    kept_f = f[face_alive]
    result = Mesh.from_indexed(v, kept_f, name=mesh.name, weld=False)
    if counters is not None:
        counters["collapses"] = total_collapses + (faces_in - len(work.faces))
        counters["heap_pops"] = total_pops
        counters["faces_in"] = faces_in
        counters["faces_out"] = len(result.faces)
    return result


# ---------------------------------------------------------------------------
# Frozen public entry point: load_mesh(path, target_faces)
# ---------------------------------------------------------------------------

def load_mesh(
    path: str | Path,
    target_faces: int | None = None,
    *,
    counters: dict | None = None,
) -> Mesh:
    """Load a triangle mesh by file path or built-in benchmark name, optionally simplified.

    Frozen signature (PLAN.md section 3): ``load_mesh(path, target_faces) -> Mesh``.
    """
    key = str(path).strip()
    lower = key.lower()

    if lower in BUILTIN_MESHES:
        v, f = BUILTIN_MESHES[lower]()
        mesh = Mesh.from_indexed(v, f, name=lower, weld=True)
    else:
        resolved = Path(BENCHMARK_ALIASES.get(lower, key))
        if not resolved.exists():
            alt = Path("data/meshes") / key
            if alt.exists():
                resolved = alt
            else:
                raise FileNotFoundError(f"mesh not found: {path}")
        suffix = resolved.suffix.lower()
        if suffix == ".stl":
            v, f = _read_stl(resolved)
        elif suffix == ".obj":
            v, f = _read_obj(resolved)
        else:
            try:
                import trimesh

                tm = trimesh.load(str(resolved), force="mesh")
                v, f = np.asarray(tm.vertices, dtype=float), np.asarray(tm.faces, dtype=np.int64)
            except Exception as exc:  # pragma: no cover
                raise ValueError(f"unsupported mesh format {suffix}: {exc}") from exc
        mesh = Mesh.from_indexed(v, f, name=resolved.stem, weld=True)

    if target_faces is not None and len(mesh.faces) > int(target_faces):
        mesh = simplify_mesh(mesh, int(target_faces), counters=counters)
    elif counters is not None:
        counters["collapses"] = 0
        counters["heap_pops"] = 0
        counters["faces_in"] = len(mesh.faces)
        counters["faces_out"] = len(mesh.faces)
    return mesh
