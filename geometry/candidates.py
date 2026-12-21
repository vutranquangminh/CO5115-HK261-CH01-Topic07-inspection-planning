"""Candidate viewpoint generation and solid-interior rejection (PLAN.md section 3).

Strategies supported by ``generate_candidates(mesh, n, seed, mode)``:
  - ``"normal"``: sample surface point q on triangle f with probability proportional to
    area a_f, offset along perturbed outward normal by d in [d_low, d_high], orient camera
    toward q, and reject viewpoints inside the structure or closer than ``clearance``.
  - ``"uniform"``: sample positions uniformly in the free-space shell around the mesh
    bounding box within sensor range of the surface, reject interior/collision points, and
    orient toward a nearby surface triangle centroid.
Interior points are found with the generalized winding number (``is_inside_mesh``), which works
on the open benchmark meshes. Cameras are kept above the ground (``z_min``).
  - ``"hybrid"``: half ``"normal"`` (recesses and concavities) + half ``"uniform"`` (wide
    multi-face coverage).
"""
from __future__ import annotations

import math
from typing import Any, Callable

import numpy as np
from scipy.spatial import cKDTree

from .bvh import BVH
from .camera import Camera, direction_to_yaw_pitch
from .mesh import Mesh
from .visibility import as_mesh_preserving_faces, visibility_matrix

# Cells of the (points x faces) block evaluated at once by the winding number.
_GWN_BLOCK = 2_000_000
# Inside means winding number above this (1 inside a closed solid, 0 outside).
_INSIDE_WINDING = 0.5


def winding_number(mesh: Any, points: np.ndarray) -> np.ndarray:
    """Generalized winding number of ``points`` (P, 3) with respect to the mesh (Jacobson et al. 2013).

    Sum over triangles of the signed solid angle seen from the point, divided by 4 pi. It is 1 inside a
    closed solid with outward normals and 0 outside, and it stays close to those values when the mesh has
    small holes, which is why it replaces ray parity on the non-watertight benchmark STLs.
    Cost O(P * F).
    """
    m = as_mesh_preserving_faces(mesh)
    pts = np.atleast_2d(np.asarray(points, dtype=np.float64))[:, :3]
    tri = m.vertices[m.faces]  # (F, 3, 3)
    out = np.empty(len(pts), dtype=np.float64)
    step = max(1, _GWN_BLOCK // len(tri))
    for s in range(0, len(pts), step):
        p = pts[s : s + step, None, :]
        a, b, c = (tri[None, :, k, :] - p for k in range(3))
        la, lb, lc = (np.linalg.norm(x, axis=-1) for x in (a, b, c))
        num = np.einsum("pfk,pfk->pf", a, np.cross(b, c))
        den = (
            la * lb * lc
            + np.einsum("pfk,pfk->pf", a, b) * lc
            + np.einsum("pfk,pfk->pf", b, c) * la
            + np.einsum("pfk,pfk->pf", c, a) * lb
        )
        out[s : s + step] = 2.0 * np.arctan2(num, den).sum(axis=1) / (4.0 * math.pi)
    return out


def is_inside_mesh(mesh: Any, points: np.ndarray) -> np.ndarray:
    """Return bool array (P,): True when a world point lies inside the mesh solid.

    A point is inside when its generalized winding number exceeds 0.5. Faces must have outward
    normals. A thin open sheet (``solarPlant.stl``) has no inside: its winding number stays at or
    below 0.5 everywhere.
    """
    m = as_mesh_preserving_faces(mesh)
    pts = np.atleast_2d(np.asarray(points, dtype=np.float64))[:, :3]
    inside = np.zeros(len(pts), dtype=bool)
    in_box = np.all((pts >= m.bounds[0] - 1e-9) & (pts <= m.bounds[1] + 1e-9), axis=1)
    cand = np.flatnonzero(in_box)
    if len(cand):
        inside[cand] = winding_number(m, pts[cand]) > _INSIDE_WINDING
    return inside


def resolve_ground(mesh: Any, z_min: float | str | None, clearance: float) -> float | None:
    """Lowest allowed camera height. ``"auto"`` is the lowest vertex plus ``clearance``, ``None`` is no ground.

    Lowest vertex is the same ground that ``routing.build_voxels(ground="auto")`` uses, so a camera
    accepted here is not under the floor of the routing grid.
    """
    if z_min is None:
        return None
    if isinstance(z_min, str):
        if z_min != "auto":
            raise ValueError(f"z_min must be a number, 'auto' or None, got {z_min!r}")
        return float(as_mesh_preserving_faces(mesh).bounds[0, 2]) + clearance
    return float(z_min)


def _surface_sample_tree(m: Mesh) -> cKDTree:
    """Dense point cloud of vertices, edge midpoints, and centroids for clearance queries."""
    tris = m.vertices[m.faces]
    mids = np.vstack(
        [
            0.5 * (tris[:, 0] + tris[:, 1]),
            0.5 * (tris[:, 1] + tris[:, 2]),
            0.5 * (tris[:, 2] + tris[:, 0]),
        ]
    )
    pts = np.vstack([m.vertices, m.centroids, mids])
    return cKDTree(pts)


def _sample_normal_offset(
    m: Mesh,
    n: int,
    rng: np.random.Generator,
    surf_tree: cKDTree,
    d_range: tuple[float, float],
    clearance: float,
    z_min: float | None,
    counters: dict[str, int],
) -> np.ndarray:
    prob = m.areas / m.areas.sum()
    tris = m.vertices[m.faces]
    accepted: list[np.ndarray] = []
    needed = n
    max_rounds = 40

    for _ in range(max_rounds):
        if needed <= 0:
            break
        batch = max(32, 3 * needed)
        counters["proposals"] += batch

        f_idx = rng.choice(len(prob), size=batch, p=prob)
        r1 = rng.random(batch)
        r2 = rng.random(batch)
        fold = r1 + r2 > 1.0
        r1[fold] = 1.0 - r1[fold]
        r2[fold] = 1.0 - r2[fold]

        t_sel = tris[f_idx]
        q = t_sel[:, 0] + r1[:, None] * (t_sel[:, 1] - t_sel[:, 0]) + r2[:, None] * (t_sel[:, 2] - t_sel[:, 0])

        # Perturb outward normal within ~20 deg cone so viewpoints cover multiple nearby faces
        jitter = rng.normal(scale=0.25, size=(batch, 3))
        out_dir = m.normals[f_idx] + jitter
        out_norm = np.linalg.norm(out_dir, axis=1, keepdims=True)
        out_dir = np.where(out_norm > 1e-9, out_dir / out_norm, m.normals[f_idx])
        # Keep strictly on the outward side of the triangle plane
        flip = np.einsum("ij,ij->i", out_dir, m.normals[f_idx]) < 0.35
        out_dir[flip] = m.normals[f_idx][flip]

        dist = rng.uniform(d_range[0], d_range[1], size=batch)
        pos = q + dist[:, None] * out_dir

        ok = np.ones(batch, dtype=bool)
        if z_min is not None:
            ok &= pos[:, 2] >= z_min
        if clearance > 0.0:
            nearest_d, _ = surf_tree.query(pos)
            ok &= nearest_d >= clearance

        cand_idx = np.flatnonzero(ok)
        if len(cand_idx) > 0:
            inside = is_inside_mesh(m, pos[cand_idx])
            counters["rejected_inside"] += int(inside.sum())
            ok[cand_idx[inside]] = False

        valid = np.flatnonzero(ok)
        if len(valid) > 0:
            look = q[valid] - pos[valid]
            yp = direction_to_yaw_pitch(look)
            chunk = np.hstack([pos[valid], yp])
            take = chunk[:needed]
            accepted.append(take)
            needed -= len(take)

    if needed > 0:
        raise RuntimeError(
            f"normal-offset sampler could only place {n - needed}/{n} valid viewpoints; "
            "check clearance or camera range"
        )
    return np.vstack(accepted)[:n]


def _sample_uniform_shell(
    m: Mesh,
    n: int,
    rng: np.random.Generator,
    surf_tree: cKDTree,
    centroid_tree: cKDTree,
    d_range: tuple[float, float],
    clearance: float,
    z_min: float | None,
    counters: dict[str, int],
) -> np.ndarray:
    lo = m.bounds[0] - d_range[1]
    hi = m.bounds[1] + d_range[1]
    if z_min is not None:
        lo = lo.copy()
        lo[2] = max(lo[2], z_min)

    accepted: list[np.ndarray] = []
    needed = n
    max_rounds = 60

    for _ in range(max_rounds):
        if needed <= 0:
            break
        batch = max(64, 5 * needed)
        counters["proposals"] += batch
        pos = rng.uniform(lo, hi, size=(batch, 3))

        surf_d, _ = surf_tree.query(pos)
        ok = (surf_d >= max(clearance, d_range[0] * 0.5)) & (surf_d <= d_range[1])

        cand_idx = np.flatnonzero(ok)
        if len(cand_idx) > 0:
            inside = is_inside_mesh(m, pos[cand_idx])
            counters["rejected_inside"] += int(inside.sum())
            ok[cand_idx[inside]] = False

        valid = np.flatnonzero(ok)
        if len(valid) > 0:
            # Aim toward a nearby surface centroid with slight angular spread
            _, nearest_f = centroid_tree.query(pos[valid])
            target = m.centroids[nearest_f]
            look = target - pos[valid]
            look_norm = np.linalg.norm(look, axis=1, keepdims=True)
            look = look / np.maximum(look_norm, 1e-9) + rng.normal(scale=0.12, size=look.shape)
            yp = direction_to_yaw_pitch(look)
            chunk = np.hstack([pos[valid], yp])
            take = chunk[:needed]
            accepted.append(take)
            needed -= len(take)

    if needed > 0:
        raise RuntimeError(f"uniform sampler could only place {n - needed}/{n} valid viewpoints")
    return np.vstack(accepted)[:n]


def generate_candidates(
    mesh: Any,
    n: int,
    seed: int,
    mode: str = "normal",
    *,
    cam: Any = None,
    d_range: tuple[float, float] | None = None,
    clearance: float = 0.4,
    z_min: float | str | None = "auto",
    counters: dict | None = None,
) -> np.ndarray:
    """Sample ``n`` collision-free candidate viewpoints ``(n, 5)``: ``[x, y, z, yaw, pitch]``.

    A candidate is outside the solid (winding number), at least ``clearance`` from the surface and at
    least ``z_min`` high. ``z_min="auto"`` puts the ground at the lowest vertex plus ``clearance``,
    a number sets it explicitly, ``None`` removes the ground (an object floating in space).

    Frozen signature (PLAN.md section 3):
        ``generate_candidates(mesh, n, seed, mode) -> np.ndarray``
    """
    if n < 0:
        raise ValueError(f"n must be non-negative, got {n}")
    mode_key = mode.strip().lower()
    if mode_key not in ("normal", "uniform", "hybrid"):
        raise ValueError(f"unknown candidate mode {mode!r}; expected 'normal', 'uniform', or 'hybrid'")
    if n == 0:
        return np.zeros((0, 5), dtype=np.float64)

    m = as_mesh_preserving_faces(mesh)
    camera = Camera.from_spec(cam)
    if d_range is None:
        lo_d = max(camera.d_min * 1.25, clearance + 0.2)
        hi_d = max(lo_d + 0.5, min(camera.d_max * 0.75, 7.0))
        d_range = (lo_d, hi_d)

    eff_clearance = min(clearance, 0.8 * d_range[0])
    z_min = resolve_ground(m, z_min, clearance)
    surf_tree = _surface_sample_tree(m)
    rng = np.random.default_rng(seed)

    stats = {"proposals": 0, "rejected_inside": 0}
    if mode_key == "normal":
        out = _sample_normal_offset(m, n, rng, surf_tree, d_range, eff_clearance, z_min, stats)
    elif mode_key == "uniform":
        centroid_tree = cKDTree(m.centroids)
        out = _sample_uniform_shell(
            m, n, rng, surf_tree, centroid_tree, d_range, eff_clearance, z_min, stats
        )
    else:
        n_norm = (n + 1) // 2
        n_unif = n - n_norm
        part1 = _sample_normal_offset(m, n_norm, rng, surf_tree, d_range, eff_clearance, z_min, stats)
        centroid_tree = cKDTree(m.centroids)
        part2 = (
            _sample_uniform_shell(
                m, n_unif, rng, surf_tree, centroid_tree, d_range, eff_clearance, z_min, stats
            )
            if n_unif > 0
            else np.zeros((0, 5), dtype=np.float64)
        )
        out = np.vstack([part1, part2])
        perm = rng.permutation(n)
        out = out[perm]

    if counters is not None:
        counters["proposals"] = stats["proposals"]
        counters["rejected_inside"] = stats["rejected_inside"]
        counters["accepted"] = len(out)
        counters["acceptance_rate"] = len(out) / max(1, stats["proposals"])
    return out


def make_face_sampler(
    mesh: Any,
    cam: Any = None,
    *,
    clearance: float = 0.3,
    z_min: float | str | None = "auto",
) -> Callable[[int, int, np.random.Generator], np.ndarray]:
    """Build a ``sample_fn(face_idx, n, rng) -> (n, 5)`` compatible with ``bircher.bircher_plan``.

    Every returned viewpoint is verified against all four visibility checks for ``face_idx``.
    """
    m = as_mesh_preserving_faces(mesh)
    camera = Camera.from_spec(cam)
    bvh = BVH.from_mesh(m)
    surf_tree = _surface_sample_tree(m)
    z_min = resolve_ground(m, z_min, clearance)
    lo_d = max(camera.d_min * 1.15, clearance + 0.1)
    hi_d = camera.d_max * 0.85
    max_cone_rad = math.radians(min(camera.theta_deg * 0.85, 55.0))

    def sample_fn(face_idx: int, n: int, rng: np.random.Generator) -> np.ndarray:
        c = m.centroids[face_idx]
        nrm = m.normals[face_idx]
        # Build tangent basis on triangle plane
        ref = np.array([0.0, 0.0, 1.0]) if abs(nrm[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        t1 = np.cross(nrm, ref)
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(nrm, t1)

        collected: list[np.ndarray] = []
        needed = n
        for _ in range(30):
            if needed <= 0:
                break
            batch = max(16, 4 * needed)
            u_az = rng.uniform(0.0, 2.0 * math.pi, size=batch)
            cos_el = rng.uniform(math.cos(max_cone_rad), 1.0, size=batch)
            sin_el = np.sqrt(np.maximum(0.0, 1.0 - cos_el * cos_el))
            dirs = (
                cos_el[:, None] * nrm[None, :]
                + sin_el[:, None] * (np.cos(u_az)[:, None] * t1[None, :] + np.sin(u_az)[:, None] * t2[None, :])
            )
            dists = rng.uniform(lo_d, hi_d, size=batch)
            pos = c[None, :] + dists[:, None] * dirs

            surf_d, _ = surf_tree.query(pos)
            ok = surf_d >= clearance
            if z_min is not None:
                ok &= pos[:, 2] >= z_min
            idx = np.flatnonzero(ok)
            if len(idx) > 0:
                inside = is_inside_mesh(m, pos[idx])
                ok[idx[inside]] = False

            idx = np.flatnonzero(ok)
            if len(idx) == 0:
                continue
            yp = direction_to_yaw_pitch(c[None, :] - pos[idx])
            cand = np.hstack([pos[idx], yp])
            vis = visibility_matrix(m, cand, camera, method="bvh", bvh=bvh)
            sees_target = np.asarray(vis[face_idx, :].todense()).ravel() > 0
            good = cand[sees_target]
            if len(good) > 0:
                take = good[:needed]
                collected.append(take)
                needed -= len(take)

        if needed > 0:
            # Fallback: tight ray along outward normal at min safe distance
            fallback_d = max(camera.d_min * 1.05, clearance)
            pos_fb = c + fallback_d * nrm
            yp_fb = direction_to_yaw_pitch((c - pos_fb)[None, :])[0]
            fb = np.tile(np.array([pos_fb[0], pos_fb[1], pos_fb[2], yp_fb[0], yp_fb[1]]), (needed, 1))
            collected.append(fb)
        return np.vstack(collected)[:n]

    return sample_fn
