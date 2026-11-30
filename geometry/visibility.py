"""Four-check camera visibility and sparse matrix assembly (PLAN.md section 3).

For every pair (face f, candidate viewpoint v), face f is visible from v iff:
  1. Range check:      d_min <= ||c_f - p_v||_2 <= d_max
  2. Frustum check:    c_f lies inside the rectangular pyramid (fov_h, fov_v) or cone (fov)
  3. Incidence check:  angle(p_v - c_f, n_f) <= theta_max  <=>  -(u . n_f) >= cos(theta_max)
  4. Occlusion check:  segment p_v -> c_f hits no other triangle f' != f in (eps, d - eps)

Checks 1-3 are O(1) vectorised arithmetic per pair and filter out >90% of pairs before
Check 4 (BVH ray casting, O(log |F|) per surviving ray).
"""
from __future__ import annotations

from typing import Any

import numpy as np
import scipy.sparse as sp

from .bvh import BVH, bruteforce_any_hit_before
from .camera import Camera, camera_basis
from .mesh import Mesh


def as_mesh_preserving_faces(mesh: Any) -> Mesh:
    """Wrap any object with (.vertices, .faces, .normals, .areas) without reordering faces."""
    if isinstance(mesh, Mesh):
        return mesh
    v = np.asarray(mesh.vertices, dtype=np.float64)
    f = np.asarray(mesh.faces, dtype=np.int64)
    normals = np.asarray(mesh.normals, dtype=np.float64)
    areas = np.asarray(mesh.areas, dtype=np.float64)
    centroids = v[f].mean(axis=1)
    bounds = np.vstack([v.min(axis=0), v.max(axis=0)])
    return Mesh(
        vertices=v,
        faces=f,
        normals=normals,
        areas=areas,
        centroids=centroids,
        bounds=bounds,
        name=getattr(mesh, "name", ""),
    )


def visibility_matrix(
    mesh: Any,
    cands: np.ndarray,
    cam: Any = None,
    *,
    method: str = "bvh",
    bvh: BVH | None = None,
    cand_chunk: int = 256,
    counters: dict | None = None,
) -> sp.csr_matrix:
    """Compute the sparse 0/1 visibility matrix of shape (|F|, |V|).

    Frozen signature (PLAN.md section 3):
        ``visibility_matrix(mesh, cands, cam) -> scipy.sparse.csr_matrix``
    """
    m = as_mesh_preserving_faces(mesh)
    vp = np.asarray(cands, dtype=np.float64)
    if vp.ndim != 2 or vp.shape[1] != 5:
        raise ValueError(f"cands must have shape (|V|, 5), got {vp.shape}")
    if method not in ("bvh", "bruteforce"):
        raise ValueError(f"unknown visibility method {method!r}; expected 'bvh' or 'bruteforce'")

    camera = Camera.from_spec(cam)
    n_faces = len(m.faces)
    n_views = len(vp)

    if n_views == 0:
        if counters is not None:
            counters.update(
                total_pairs=0,
                pass_range=0,
                pass_frustum=0,
                pass_incidence=0,
                rays_cast=0,
                visible_pairs=0,
                bvh_nodes=0,
                bvh_node_visits=0,
                ray_tri_tests=0,
                coverable_faces=0,
                coverable_area_fraction=0.0,
            )
        return sp.csr_matrix((n_faces, 0), dtype=np.int8)

    if method == "bvh" and bvh is None:
        bvh = BVH.from_mesh(m)

    pos_all = vp[:, :3]
    fwd_all, right_all, up_all = camera_basis(vp[:, 3], vp[:, 4])

    centroids = m.centroids  # (F, 3)
    normals = m.normals      # (F, 3)
    d_min_sq = camera.d_min * camera.d_min
    d_max_sq = camera.d_max * camera.d_max
    cos_theta = camera.cos_theta
    use_cone = camera.fov_deg is not None
    cos_cone = camera.cos_half_cone
    tan_h = camera.tan_half_h
    tan_v = camera.tan_half_v

    total_range = 0
    total_frustum = 0
    total_incidence = 0
    ray_counters: dict[str, int] = {"bvh_node_visits": 0, "ray_tri_tests": 0}

    row_chunks: list[np.ndarray] = []
    col_chunks: list[np.ndarray] = []

    for v_start in range(0, n_views, cand_chunk):
        v_end = min(n_views, v_start + cand_chunk)
        pos = pos_all[v_start:v_end]       # (B, 3)
        fwd = fwd_all[v_start:v_end]       # (B, 3)
        right = right_all[v_start:v_end]   # (B, 3)
        up = up_all[v_start:v_end]         # (B, 3)

        # Vector from viewpoint v to face centroid f: shape (F, B, 3)
        vec = centroids[:, None, :] - pos[None, :, :]
        dist_sq = np.einsum("fbk,fbk->fb", vec, vec)

        # Check 1 (cheapest): depth range [d_min, d_max]
        mask_range = (dist_sq >= d_min_sq) & (dist_sq <= d_max_sq)
        f_idx, b_idx = np.nonzero(mask_range)
        total_range += len(f_idx)
        if len(f_idx) == 0:
            continue

        v_rel = vec[f_idx, b_idx]  # (P, 3)
        dist = np.sqrt(dist_sq[f_idx, b_idx])

        # Check 2: camera frustum (rectangular pyramid or cone)
        z_cam = np.einsum("pk,pk->p", v_rel, fwd[b_idx])
        if use_cone:
            in_frustum = z_cam >= dist * cos_cone
        else:
            x_cam = np.abs(np.einsum("pk,pk->p", v_rel, right[b_idx]))
            y_cam = np.abs(np.einsum("pk,pk->p", v_rel, up[b_idx]))
            in_frustum = (z_cam > 0.0) & (x_cam <= z_cam * tan_h) & (y_cam <= z_cam * tan_v)

        if not np.any(in_frustum):
            continue
        f_idx = f_idx[in_frustum]
        b_idx = b_idx[in_frustum]
        v_rel = v_rel[in_frustum]
        dist = dist[in_frustum]
        total_frustum += len(f_idx)

        # Check 3: surface incidence angle (-ray_dir . face_normal >= cos(theta_max))
        ray_dir = v_rel / dist[:, None]
        cos_inc = -np.einsum("pk,pk->p", ray_dir, normals[f_idx])
        good_inc = cos_inc >= cos_theta
        if not np.any(good_inc):
            continue
        f_idx = f_idx[good_inc]
        b_idx = b_idx[good_inc]
        ray_dir = ray_dir[good_inc]
        dist = dist[good_inc]
        total_incidence += len(f_idx)

        # Check 4 (most expensive): occlusion ray cast
        origins = pos[b_idx]
        if method == "bvh":
            assert bvh is not None
            blocked = bvh.any_hit_before(origins, ray_dir, dist, f_idx, counters=ray_counters)
        else:
            blocked = bruteforce_any_hit_before(m, origins, ray_dir, dist, f_idx, counters=ray_counters)

        vis_mask = ~blocked
        if np.any(vis_mask):
            row_chunks.append(f_idx[vis_mask])
            col_chunks.append(b_idx[vis_mask] + v_start)

    if row_chunks:
        rows = np.concatenate(row_chunks)
        cols = np.concatenate(col_chunks)
        data = np.ones(len(rows), dtype=np.int8)
        vis = sp.csr_matrix((data, (rows, cols)), shape=(n_faces, n_views), dtype=np.int8)
        vis.sum_duplicates()
        vis.data[:] = 1
    else:
        vis = sp.csr_matrix((n_faces, n_views), dtype=np.int8)

    if counters is not None:
        seen_faces = np.asarray(vis.sum(axis=1)).ravel() > 0
        total_area = float(m.areas.sum())
        counters.update(
            total_pairs=n_faces * n_views,
            pass_range=total_range,
            pass_frustum=total_frustum,
            pass_incidence=total_incidence,
            rays_cast=total_incidence,
            visible_pairs=int(vis.nnz),
            bvh_nodes=bvh.n_nodes if bvh is not None else 0,
            bvh_node_visits=int(ray_counters["bvh_node_visits"]),
            ray_tri_tests=int(ray_counters["ray_tri_tests"]),
            coverable_faces=int(seen_faces.sum()),
            coverable_area_fraction=float(m.areas[seen_faces].sum() / total_area) if total_area > 0 else 0.0,
        )
    return vis
