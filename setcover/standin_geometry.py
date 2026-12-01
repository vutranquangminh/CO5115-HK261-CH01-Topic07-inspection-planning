"""TEMPORARY stand-in for geometry/ (owned by TV1), used only to feed setcover/.

Numbers produced with this module are PRELIMINARY: visibility is tested at the
triangle centroid only, occlusion is brute-force Moller-Trumbore, and the meshes
are synthetic extruded footprints (L-block, U-block). Replace with geometry/
(BVH ray casting, real meshes) for the final report.

The four visibility checks follow the shared definition of the report:
  (1) centroid inside the camera FOV cone, (2) d_min <= distance <= d_max,
  (3) incidence angle <= theta, (4) segment viewpoint->centroid not blocked.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

FOOTPRINTS = {
    # counter-clockwise polygons (x, y) in metres; height 10 m
    "L": [(0, 0), (20, 0), (20, 10), (10, 10), (10, 20), (0, 20)],
    "U": [(0, 0), (25, 0), (25, 20), (17.5, 20), (17.5, 7.5), (7.5, 7.5), (7.5, 20), (0, 20)],
}


@dataclass
class Mesh:
    name: str
    tris: np.ndarray      # (n, 3, 3)
    normals: np.ndarray   # (n, 3) unit, outward
    area: np.ndarray      # (n,)
    centroid: np.ndarray  # (n, 3)
    footprint: list
    height: float


def _quad(p0, p1, p2, p3):
    """Two triangles for quad p0-p1-p2-p3 (counter-clockwise seen from outside)."""
    return [(p0, p1, p2), (p0, p2, p3)]


def _point_in_poly(x, y, poly):
    inside = np.zeros_like(x, dtype=bool)
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        cond = (y1 > y) != (y2 > y)
        xint = (x2 - x1) * (y - y1) / (y2 - y1 + 1e-300) + x1
        inside ^= cond & (x < xint)
    return inside


Z_LEVELS = (0.0, 1.5, 3.5, 6.0, 10.0)   # uneven wall rows -> triangle areas differ


def extruded_mesh(name: str, cell: float = 2.5, z_levels=Z_LEVELS) -> Mesh:
    """Extruded footprint. Walls: cell-wide columns, uneven rows (areas 1.875..5 m^2);
    roof: cell x cell squares (3.125 m^2 triangles). No ground face."""
    poly = FOOTPRINTS[name]
    height = float(z_levels[-1])
    tris = []
    for i in range(len(poly)):                       # walls
        a = np.array(poly[i], float)
        b = np.array(poly[(i + 1) % len(poly)], float)
        L = np.linalg.norm(b - a)
        ns = int(round(L / cell))
        for s in range(ns):
            p = a + (b - a) * s / ns
            q = a + (b - a) * (s + 1) / ns
            for z0, z1 in zip(z_levels[:-1], z_levels[1:]):
                tris += _quad((*p, z0), (*q, z0), (*q, z1), (*p, z1))
    xs = np.array([p[0] for p in poly])
    ys = np.array([p[1] for p in poly])
    for x0 in np.arange(xs.min(), xs.max() - 1e-9, cell):     # roof
        for y0 in np.arange(ys.min(), ys.max() - 1e-9, cell):
            cx, cy = np.array([x0 + cell / 2]), np.array([y0 + cell / 2])
            if _point_in_poly(cx, cy, poly)[0]:
                x1, y1 = x0 + cell, y0 + cell
                tris += _quad((x0, y0, height), (x1, y0, height), (x1, y1, height), (x0, y1, height))
    T = np.array(tris, float)
    nrm = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    area = 0.5 * np.linalg.norm(nrm, axis=1)
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
    return Mesh(name, T, nrm, area, T.mean(axis=1), poly, height)


def sample_viewpoints(mesh: Mesh, m: int, rng, d_range=(3.0, 6.0), z_min=1.0):
    """Normal-offset sampling: position p = point on a random face + d * normal,
    camera looks back along -normal. Rejects points under z_min or inside the block."""
    P, D = [], []
    prob = mesh.area / mesh.area.sum()
    while len(P) < m:
        k = 4 * (m - len(P))
        f = rng.choice(len(prob), size=k, p=prob)
        r1, r2 = rng.random(k), rng.random(k)
        flip = r1 + r2 > 1
        r1[flip], r2[flip] = 1 - r1[flip], 1 - r2[flip]
        T = mesh.tris[f]
        pts = T[:, 0] + r1[:, None] * (T[:, 1] - T[:, 0]) + r2[:, None] * (T[:, 2] - T[:, 0])
        d = rng.uniform(*d_range, size=k)
        p = pts + d[:, None] * mesh.normals[f]
        inside = _point_in_poly(p[:, 0], p[:, 1], mesh.footprint) & (p[:, 2] <= mesh.height)
        ok = (p[:, 2] >= z_min) & ~inside
        P.extend(p[ok])
        D.extend(-mesh.normals[f][ok])
    return np.array(P[:m]), np.array(D[:m])


def _segment_blocked(o, targets, tris, skip, eps=1e-7):
    """For one origin o and many targets, True if segment o->target hits a triangle
    other than the target's own triangle (Moller-Trumbore, vectorised)."""
    d = targets - o                                    # (r, 3)
    v0, e1, e2 = tris[:, 0], tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]   # (t, 3)
    pvec = np.cross(d[:, None, :], e2[None, :, :])    # (r, t, 3)
    det = np.einsum("tk,rtk->rt", e1, pvec)
    inv = np.where(np.abs(det) > eps, 1.0 / np.where(det == 0, 1, det), 0.0)
    tvec = o - v0                                      # (t, 3)
    u = np.einsum("tk,rtk->rt", tvec, pvec) * inv
    qvec = np.cross(tvec, e1)                          # (t, 3)
    v = np.einsum("rk,tk->rt", d, qvec) * inv
    t = np.einsum("tk,tk->t", e2, qvec)[None, :] * inv
    hit = (np.abs(det) > eps) & (u >= -eps) & (v >= -eps) & (u + v <= 1 + eps) & (t > eps) & (t < 1 - 1e-6)
    hit[np.arange(len(skip)), skip] = False
    return hit.any(axis=1)


def visibility_matrix(mesh: Mesh, P, D, theta_deg=60.0, fov_deg=90.0, d_min=1.0, d_max=8.0):
    m, n = len(P), len(mesh.area)
    cos_half = np.cos(np.radians(fov_deg / 2))
    cos_theta = np.cos(np.radians(theta_deg))
    rows, cols = [], []
    for i in range(m):
        vec = mesh.centroid - P[i]
        dist = np.linalg.norm(vec, axis=1)
        u = vec / dist[:, None]
        ok = (dist >= d_min) & (dist <= d_max)                       # (2)
        ok &= u @ D[i] >= cos_half                                   # (1)
        ok &= np.einsum("nk,nk->n", -u, mesh.normals) >= cos_theta   # (3)
        cand = np.flatnonzero(ok)
        if len(cand):
            blocked = _segment_blocked(P[i], mesh.centroid[cand], mesh.tris, cand)   # (4)
            vis = cand[~blocked]
            rows += [i] * len(vis)
            cols += list(vis)
    return sp.csr_matrix((np.ones(len(rows), bool), (rows, cols)), shape=(m, n))


def facade_disk_instance(n_cells: int, m: int, radius: float, rng):
    """Scaling family without occlusion: a planar facade of ~n_cells unit cells,
    viewpoints see the cells within `radius` of their projection (disk cover).
    Used only for the scaling study of the set cover algorithms."""
    side = int(np.ceil(np.sqrt(n_cells)))
    gx, gy = np.meshgrid(np.arange(side) + 0.5, np.arange(side) + 0.5)
    cells = np.column_stack([gx.ravel(), gy.ravel()])[:n_cells]
    # half of the viewpoints over random cells (guarantees coverage), half uniform
    centres = np.vstack([cells[rng.choice(n_cells, m // 2, replace=False)] + rng.uniform(-0.5, 0.5, (m // 2, 2)),
                         rng.uniform(0, side, (m - m // 2, 2))])
    tree = cKDTree(cells)
    nbrs = tree.query_ball_point(centres, r=radius)
    rows = np.repeat(np.arange(m), [len(x) for x in nbrs])
    cols = np.concatenate([np.asarray(x, dtype=np.int64) for x in nbrs])
    vis = sp.csr_matrix((np.ones(len(rows), bool), (rows, cols)), shape=(m, n_cells))
    return vis, np.ones(n_cells)
