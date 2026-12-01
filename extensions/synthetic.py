"""Synthetic stand-in for geometry/ and routing/: a box building with exact convex visibility.

The building is a box on the ground. A front-facing face of a convex polytope is never occluded, so
visibility needs no ray casting: a viewpoint sees a face when the centroid is in range, inside the
field of view and seen from the front. Flight distances go around the box: the box inflated by the
UAV radius is the obstacle, and paths bend only at waypoints on a slightly larger box.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path


def _hits(P: np.ndarray, Q: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """True where segment P->Q (broadcastable (..., 3)) enters the open box (lo, hi): slab method."""
    d = Q - P
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = (lo - P) / d
        t2 = (hi - P) / d
    t_in = np.fmax.reduce(np.fmin(t1, t2), axis=-1)  # fmin/fmax ignore nan from 0/0
    t_out = np.fmin.reduce(np.fmax(t1, t2), axis=-1)
    return np.fmax(t_in, 0.0) < np.fmin(t_out, 1.0)


def box_scene(n_cands: int = 300, seed: int = 0, size=(10.0, 6.0, 4.0), cell: float = 1.0,
              standoff=(1.5, 8.0), half_fov_deg: float = 30.0, max_incidence_deg: float = 75.0,
              uav_radius: float = 0.3, ensure_coverable: bool = True) -> SimpleNamespace:
    """Random inspection scene around a box; returns (mesh, cands, Vis, areas, D, leg, waypoints, coverable).

    Vis is exact for the convex box (no ray casting). D is the collision-free flight distance:
    straight when the segment misses the inflated box, else the best route through the waypoint
    graph. D is approximately metric (no metric closure); real runs use routing/'s closed D.
    leg(u, v) returns the (m, 3) polyline realising D[u, v].
    Time: Vis O(|F||V|); D O(|V|^2 W + |V| W^2) with W waypoints. Memory: O(|F||V| + |V|^2),
    the dense bool visibility block and the dense D; the min-plus products run in chunks.
    """
    if n_cands < 1:
        raise ValueError("n_cands must be >= 1")
    rng = np.random.default_rng(seed)
    Lx, Ly, Lz = size
    # mesh: 5 faces (no bottom), each a grid of cells of side <= cell, 2 triangles per cell
    sides = [((0, 0, 0), (0, Ly, 0), (0, 0, Lz), (-1, 0, 0)), ((Lx, 0, 0), (0, Ly, 0), (0, 0, Lz), (1, 0, 0)),
             ((0, 0, 0), (Lx, 0, 0), (0, 0, Lz), (0, -1, 0)), ((0, Ly, 0), (Lx, 0, 0), (0, 0, Lz), (0, 1, 0)),
             ((0, 0, Lz), (Lx, 0, 0), (0, Ly, 0), (0, 0, 1))]
    verts, faces, normals = [], [], []
    for o, eu, ev, n in sides:
        o, eu, ev = (np.array(x, dtype=float) for x in (o, eu, ev))
        nu = int(np.ceil(np.linalg.norm(eu) / cell))
        nv = int(np.ceil(np.linalg.norm(ev) / cell))
        for i in range(nu):
            for j in range(nv):
                p = [o + eu * (i + a) / nu + ev * (j + b) / nv for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
                k = len(verts)
                verts += p
                faces += [(k, k + 1, k + 2), (k, k + 2, k + 3)]
                normals += [n, n]
    V3 = np.array(verts, dtype=float)
    F3 = np.array(faces, dtype=int)
    N = np.array(normals, dtype=float)
    A, B, C = V3[F3[:, 0]], V3[F3[:, 1]], V3[F3[:, 2]]
    areas = 0.5 * np.linalg.norm(np.cross(B - A, C - A), axis=1)
    mesh = SimpleNamespace(vertices=V3, faces=F3, normals=N, areas=areas)
    centroid = (A + B + C) / 3.0

    # candidates
    f = rng.choice(len(areas), size=n_cands, p=areas / areas.sum())
    r1, r2 = np.sqrt(rng.random(n_cands))[:, None], rng.random(n_cands)[:, None]
    p = (1 - r1) * A[f] + r1 * (1 - r2) * B[f] + r1 * r2 * C[f]
    s = rng.uniform(standoff[0], standoff[1], size=(n_cands, 1))
    pos = p + s * N[f] + rng.uniform(-0.5, 0.5, size=(n_cands, 3))
    pos[:, 2] = np.maximum(pos[:, 2], 0.5)
    axis = (p - pos) / np.linalg.norm(p - pos, axis=1, keepdims=True)

    cos_fov = np.cos(np.radians(half_fov_deg))
    cos_inc = np.cos(np.radians(max_incidence_deg))
    d_max = 1.5 * standoff[1]

    def visibility(pos, axis):
        w = centroid[:, None, :] - pos[None, :, :]  # (F, V, 3)
        dist = np.linalg.norm(w, axis=2)
        safe = np.where(dist > 0, dist, 1.0)
        in_fov = np.einsum("fvk,vk->fv", w, axis) / safe >= cos_fov
        front = -np.einsum("fk,fvk->fv", N, w) / safe >= cos_inc
        return (dist <= d_max) & in_fov & front

    dense = visibility(pos, axis)
    if ensure_coverable:
        miss = np.flatnonzero(~dense.any(axis=1))
        if len(miss):
            pos = np.vstack([pos, centroid[miss] + np.mean(standoff) * N[miss]])
            axis = np.vstack([axis, -N[miss]])
            dense = visibility(pos, axis)
    coverable = float(areas[dense.any(axis=1)].sum() / areas.sum())
    yaw = np.arctan2(axis[:, 1], axis[:, 0])
    pitch = np.arcsin(np.clip(axis[:, 2], -1.0, 1.0))
    cands = np.column_stack([pos, yaw, pitch])
    Vis = sparse.csr_matrix(dense.astype(np.int8))

    # waypoints on the box inflated by uav_radius + 0.25
    lo = np.full(3, -uav_radius)
    hi = np.array(size, dtype=float) + uav_radius
    g = uav_radius + 0.25
    xs, ys, zt = (-g, Lx + g), (-g, Ly + g), Lz + g
    pts = []
    for x in xs:
        for y in ys:
            pts.append(np.column_stack([np.full(int(np.ceil(zt - 0.5)) + 1, x), np.full(int(np.ceil(zt - 0.5)) + 1, y),
                                        np.linspace(0.5, zt, int(np.ceil(zt - 0.5)) + 1)]))
    for (x0, y0), (x1, y1) in [((xs[0], ys[0]), (xs[1], ys[0])), ((xs[1], ys[0]), (xs[1], ys[1])),
                               ((xs[1], ys[1]), (xs[0], ys[1])), ((xs[0], ys[1]), (xs[0], ys[0]))]:
        m = int(np.ceil(np.hypot(x1 - x0, y1 - y0))) + 1
        pts.append(np.column_stack([np.linspace(x0, x1, m), np.linspace(y0, y1, m), np.full(m, zt)]))
    wp = np.unique(np.round(np.vstack(pts), 9), axis=0)
    nW = len(wp)
    wdist = np.linalg.norm(wp[:, None, :] - wp[None, :, :], axis=2)
    wfree = ~_hits(wp[:, None, :], wp[None, :, :], lo, hi)
    np.fill_diagonal(wfree, False)
    dW, pred = shortest_path(sparse.csr_matrix(np.where(wfree, wdist, 0.0)), directed=False,
                             return_predecessors=True)

    # D: straight when free, else best route through the waypoints
    nV = len(pos)
    e = np.where(~_hits(pos[:, None, :], wp[None, :, :], lo, hi),
                 np.linalg.norm(pos[:, None, :] - wp[None, :, :], axis=2), np.inf)  # (V, W)
    direct = np.empty((nV, nV), dtype=bool)
    D = np.empty((nV, nV))
    step = 64
    for c0 in range(0, nV, step):
        c1 = min(c0 + step, nV)
        direct[c0:c1] = ~_hits(pos[c0:c1, None, :], pos[None, :, :], lo, hi)
        T = (e[c0:c1, :, None] + dW[None, :, :]).min(axis=1)  # (c, W): min_a e[u,a] + dW[a,b]
        route = (T[:, None, :] + e[None, :, :]).min(axis=2)  # (c, V): min_b T[u,b] + e[v,b]
        eu = np.linalg.norm(pos[c0:c1, None, :] - pos[None, :, :], axis=2)
        D[c0:c1] = np.where(direct[c0:c1], eu, route)
    D = np.minimum(D, D.T)
    np.fill_diagonal(D, 0.0)
    if not np.isfinite(D).all():
        raise ValueError("a candidate cannot reach the waypoint graph; lower uav_radius or standoff[0]")

    def leg(u: int, v: int) -> np.ndarray:
        """Polyline (m, 3) from pos_u to pos_v realising D[u, v]; O(W^2) per call."""
        if direct[u, v]:
            return np.array([pos[u], pos[v]])
        a, b = np.unravel_index(np.argmin(e[u][:, None] + dW + e[v][None, :]), (nW, nW))
        path = [b]
        while path[-1] != a:
            path.append(pred[a, path[-1]])
        return np.vstack([pos[u], wp[path[::-1]], pos[v]])

    return SimpleNamespace(mesh=mesh, cands=cands, Vis=Vis, areas=areas, D=D, leg=leg, waypoints=wp,
                           coverable=coverable)
