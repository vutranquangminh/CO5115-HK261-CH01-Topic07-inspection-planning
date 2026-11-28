"""Bounding Volume Hierarchy (BVH) and Moller-Trumbore ray-triangle queries.

Data structure and complexity (REQUIREMENTS.md section 3, point 3):
  - Binary Axis-Aligned Bounding Box (AABB) tree built top-down using an 8-bin Surface Area
    Heuristic (SAH) along the longest centroid axis (median split fallback).
  - Build time: O(|F| log |F|); tree space: O(|F|) with at most 2 * ceil(|F| / L) - 1 nodes
    for leaf size L = 8.
  - Occlusion query ``any_hit_before``: active-wavefront DFS over BVH nodes, visiting O(log |F|)
    AABBs per ray on non-degenerate surface meshes (O(|F|) worst case) and executing vectorised
    slab and Moller-Trumbore tests in NumPy chunks.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .mesh import Mesh

_BARY_EPS = 1e-7
_DET_EPS = 1e-11
_RAY_PACKET = 16_384


@dataclass
class BVH:
    """Flat-array binary AABB tree over mesh triangles."""

    v0: np.ndarray         # (M, 3) reordered triangle vertex 0
    e1: np.ndarray         # (M, 3) v1 - v0
    e2: np.ndarray         # (M, 3) v2 - v0
    tri_order: np.ndarray  # (M,) original face index for each slot in [0..M)
    bbox_min: np.ndarray   # (K, 3) node AABB min
    bbox_max: np.ndarray   # (K, 3) node AABB max
    left: np.ndarray       # (K,) left child index (-1 for leaf)
    right: np.ndarray      # (K,) right child index (-1 for leaf)
    start: np.ndarray      # (K,) start offset in tri_order for leaf
    count: np.ndarray      # (K,) triangle count (> 0 only for leaves)

    @property
    def n_nodes(self) -> int:
        return len(self.left)

    @classmethod
    def from_mesh(cls, mesh: Mesh, leaf_size: int = 8, n_bins: int = 8) -> "BVH":
        tris = mesh.vertices[mesh.faces]  # (M, 3, 3)
        tri_min = tris.min(axis=1)
        tri_max = tris.max(axis=1)
        centroids = mesh.centroids
        order = np.arange(len(mesh.faces), dtype=np.int64)

        bbox_min_list: list[np.ndarray] = []
        bbox_max_list: list[np.ndarray] = []
        left_list: list[int] = []
        right_list: list[int] = []
        start_list: list[int] = []
        count_list: list[int] = []

        def surface_area(bmin: np.ndarray, bmax: np.ndarray) -> np.ndarray | float:
            d = np.maximum(bmax - bmin, 0.0)
            return 2.0 * (d[..., 0] * d[..., 1] + d[..., 1] * d[..., 2] + d[..., 2] * d[..., 0])

        def build(lo: int, hi: int) -> int:
            node_id = len(left_list)
            idx = order[lo:hi]
            n = hi - lo
            bmin = tri_min[idx].min(axis=0)
            bmax = tri_max[idx].max(axis=0)
            bbox_min_list.append(bmin)
            bbox_max_list.append(bmax)
            left_list.append(-1)
            right_list.append(-1)
            start_list.append(lo)
            count_list.append(n)

            if n <= leaf_size:
                return node_id

            c = centroids[idx]
            cmin, cmax = c.min(axis=0), c.max(axis=0)
            ext = cmax - cmin
            axis = int(np.argmax(ext))
            if ext[axis] <= 1e-12:
                mid = lo + n // 2
            else:
                # 8-bin Surface Area Heuristic (SAH)
                coords = c[:, axis]
                scaled = (coords - cmin[axis]) / ext[axis]
                bins = np.clip((scaled * n_bins).astype(np.int64), 0, n_bins - 1)

                bin_cnt = np.bincount(bins, minlength=n_bins)
                bin_min = np.full((n_bins, 3), np.inf, dtype=np.float64)
                bin_max = np.full((n_bins, 3), -np.inf, dtype=np.float64)
                np.minimum.at(bin_min, bins, tri_min[idx])
                np.maximum.at(bin_max, bins, tri_max[idx])

                # Prefix and suffix AABBs across the n_bins - 1 split planes
                pref_min = np.minimum.accumulate(bin_min[:-1], axis=0)
                pref_max = np.maximum.accumulate(bin_max[:-1], axis=0)
                pref_cnt = np.cumsum(bin_cnt[:-1])

                suff_min = np.minimum.accumulate(bin_min[:0:-1], axis=0)[::-1]
                suff_max = np.maximum.accumulate(bin_max[:0:-1], axis=0)[::-1]
                suff_cnt = np.cumsum(bin_cnt[:0:-1])[::-1]

                valid_split = (pref_cnt > 0) & (suff_cnt > 0)
                if np.any(valid_split):
                    parent_sa = max(float(surface_area(bmin, bmax)), 1e-12)
                    costs = np.full(n_bins - 1, np.inf, dtype=np.float64)
                    sa_l = surface_area(pref_min[valid_split], pref_max[valid_split])
                    sa_r = surface_area(suff_min[valid_split], suff_max[valid_split])
                    costs[valid_split] = (
                        1.0 + (sa_l * pref_cnt[valid_split] + sa_r * suff_cnt[valid_split]) / parent_sa
                    )
                    best_bin = int(np.argmin(costs))
                    if costs[best_bin] < float(n):
                        left_mask = bins <= best_bin
                        n_left = int(left_mask.sum())
                        order[lo:hi] = np.concatenate([idx[left_mask], idx[~left_mask]])
                        mid = lo + n_left
                    else:
                        part = np.argpartition(coords, n // 2)
                        order[lo:hi] = idx[part]
                        mid = lo + n // 2
                else:
                    part = np.argpartition(coords, n // 2)
                    order[lo:hi] = idx[part]
                    mid = lo + n // 2

            count_list[node_id] = 0
            left_child = build(lo, mid)
            right_child = build(mid, hi)
            left_list[node_id] = left_child
            right_list[node_id] = right_child
            return node_id

        build(0, len(mesh.faces))
        ordered_tris = tris[order]
        return cls(
            v0=np.ascontiguousarray(ordered_tris[:, 0]),
            e1=np.ascontiguousarray(ordered_tris[:, 1] - ordered_tris[:, 0]),
            e2=np.ascontiguousarray(ordered_tris[:, 2] - ordered_tris[:, 0]),
            tri_order=order,
            bbox_min=np.asarray(bbox_min_list, dtype=np.float64),
            bbox_max=np.asarray(bbox_max_list, dtype=np.float64),
            left=np.asarray(left_list, dtype=np.int64),
            right=np.asarray(right_list, dtype=np.int64),
            start=np.asarray(start_list, dtype=np.int64),
            count=np.asarray(count_list, dtype=np.int64),
        )

    def any_hit_before(
        self,
        origins: np.ndarray,
        dirs: np.ndarray,
        max_dist: np.ndarray,
        ignore_face: np.ndarray,
        *,
        counters: dict | None = None,
    ) -> np.ndarray:
        """Return bool array (R,): True iff segment origin + t*dir (t in (eps, max_dist - eps))
        hits any triangle other than ``ignore_face``.
        """
        n_rays = len(origins)
        occluded = np.zeros(n_rays, dtype=bool)
        if n_rays == 0:
            if counters is not None:
                counters.setdefault("bvh_node_visits", 0)
                counters.setdefault("ray_tri_tests", 0)
            return occluded

        node_visits = 0
        tri_tests = 0

        for pkt_start in range(0, n_rays, _RAY_PACKET):
            pkt_end = min(n_rays, pkt_start + _RAY_PACKET)
            orig = origins[pkt_start:pkt_end]
            d = dirs[pkt_start:pkt_end]
            dist = max_dist[pkt_start:pkt_end]
            ign = ignore_face[pkt_start:pkt_end]

            t_min_ray = 1e-6 * np.maximum(1.0, dist)
            t_max_ray = dist - 1e-5 * np.maximum(1.0, dist)
            # Safe reciprocal direction for IEEE-754 slab intersection
            safe_d = np.where(np.abs(d) > 1e-15, d, np.copysign(1e-15, d))
            inv_d = 1.0 / safe_d

            occ_pkt = np.zeros(pkt_end - pkt_start, dtype=bool)
            active0 = np.flatnonzero(t_max_ray > t_min_ray)
            if len(active0) == 0:
                continue

            # Root slab check
            node_visits += len(active0)
            t0 = (self.bbox_min[0] - orig[active0]) * inv_d[active0]
            t1 = (self.bbox_max[0] - orig[active0]) * inv_d[active0]
            tmin = np.maximum(np.minimum(t0, t1).max(axis=1), t_min_ray[active0])
            tmax = np.minimum(np.maximum(t0, t1).min(axis=1), t_max_ray[active0])
            active0 = active0[tmax >= tmin]
            if len(active0) == 0:
                continue

            stack: list[tuple[int, np.ndarray]] = [(0, active0)]
            while stack:
                node, rays = stack.pop()
                rays = rays[~occ_pkt[rays]]
                if len(rays) == 0:
                    continue

                cnt = int(self.count[node])
                if cnt > 0:
                    st = int(self.start[node])
                    tri_tests += len(rays) * cnt
                    hit = _moller_trumbore_any(
                        orig[rays],
                        d[rays],
                        t_min_ray[rays],
                        t_max_ray[rays],
                        ign[rays],
                        self.v0[st : st + cnt],
                        self.e1[st : st + cnt],
                        self.e2[st : st + cnt],
                        self.tri_order[st : st + cnt],
                    )
                    occ_pkt[rays[hit]] = True
                else:
                    lc, rc = int(self.left[node]), int(self.right[node])
                    ro = orig[rays]
                    ri = inv_d[rays]
                    rt_min = t_min_ray[rays]
                    rt_max = t_max_ray[rays]

                    node_visits += 2 * len(rays)
                    tl0 = (self.bbox_min[lc] - ro) * ri
                    tl1 = (self.bbox_max[lc] - ro) * ri
                    tl_enter = np.maximum(np.minimum(tl0, tl1).max(axis=1), rt_min)
                    tl_exit = np.minimum(np.maximum(tl0, tl1).min(axis=1), rt_max)
                    hit_l = tl_exit >= tl_enter

                    tr0 = (self.bbox_min[rc] - ro) * ri
                    tr1 = (self.bbox_max[rc] - ro) * ri
                    tr_enter = np.maximum(np.minimum(tr0, tr1).max(axis=1), rt_min)
                    tr_exit = np.minimum(np.maximum(tr0, tr1).min(axis=1), rt_max)
                    hit_r = tr_exit >= tr_enter

                    # Push farther child first so closer child is popped and marks occlusions early
                    if np.any(hit_r):
                        stack.append((rc, rays[hit_r]))
                    if np.any(hit_l):
                        stack.append((lc, rays[hit_l]))

            occluded[pkt_start:pkt_end] = occ_pkt

        if counters is not None:
            counters["bvh_node_visits"] = counters.get("bvh_node_visits", 0) + node_visits
            counters["ray_tri_tests"] = counters.get("ray_tri_tests", 0) + tri_tests
        return occluded

    def count_ray_hits(self, origins: np.ndarray, direction: np.ndarray) -> np.ndarray:
        """Count forward ray-mesh intersections from ``origins`` (P, 3) along unit ``direction`` (3,)."""
        n_pts = len(origins)
        hits = np.zeros(n_pts, dtype=np.int64)
        if n_pts == 0:
            return hits

        d = np.asarray(direction, dtype=np.float64)
        safe_d = np.where(np.abs(d) > 1e-15, d, np.copysign(1e-15, d))
        inv_d = 1.0 / safe_d

        t0 = (self.bbox_min[0] - origins) * inv_d
        t1 = (self.bbox_max[0] - origins) * inv_d
        tmin = np.maximum(np.minimum(t0, t1).max(axis=1), 1e-8)
        tmax = np.maximum(t0, t1).min(axis=1)
        active0 = np.flatnonzero(tmax >= tmin)
        if len(active0) == 0:
            return hits

        stack: list[tuple[int, np.ndarray]] = [(0, active0)]
        while stack:
            node, idx = stack.pop()
            cnt = int(self.count[node])
            if cnt > 0:
                st = int(self.start[node])
                v0 = self.v0[st : st + cnt]
                e1 = self.e1[st : st + cnt]
                e2 = self.e2[st : st + cnt]
                # Single direction shared by all rays in idx
                pvec = np.cross(d[None, :], e2)  # (cnt, 3)
                det = np.einsum("tk,tk->t", e1, pvec)
                valid_det = np.abs(det) > _DET_EPS
                if not np.any(valid_det):
                    continue
                inv_det = np.where(valid_det, 1.0 / np.where(valid_det, det, 1.0), 0.0)
                tvec = origins[idx, None, :] - v0[None, :, :]  # (k, cnt, 3)
                u = np.einsum("ktd,td->kt", tvec, pvec) * inv_det[None, :]
                qvec = np.cross(tvec, e1[None, :, :])          # (k, cnt, 3)
                v_bar = np.einsum("d,ktd->kt", d, qvec) * inv_det[None, :]
                t_val = np.einsum("td,ktd->kt", e2, qvec) * inv_det[None, :]
                ok = (
                    valid_det[None, :]
                    & (u >= 0.0)
                    & (v_bar >= 0.0)
                    & (u + v_bar <= 1.0)
                    & (t_val > 1e-8)
                )
                hits[idx] += ok.sum(axis=1)
            else:
                lc, rc = int(self.left[node]), int(self.right[node])
                ro = origins[idx]
                for child in (lc, rc):
                    tc0 = (self.bbox_min[child] - ro) * inv_d
                    tc1 = (self.bbox_max[child] - ro) * inv_d
                    t_enter = np.maximum(np.minimum(tc0, tc1).max(axis=1), 1e-8)
                    t_exit = np.maximum(tc0, tc1).min(axis=1)
                    keep = t_exit >= t_enter
                    if np.any(keep):
                        stack.append((child, idx[keep]))
        return hits


def _moller_trumbore_any(
    origins: np.ndarray,     # (R, 3)
    dirs: np.ndarray,        # (R, 3)
    t_min: np.ndarray,       # (R,)
    t_max: np.ndarray,       # (R,)
    ignore_face: np.ndarray, # (R,)
    v0: np.ndarray,          # (T, 3)
    e1: np.ndarray,          # (T, 3)
    e2: np.ndarray,          # (T, 3)
    tri_ids: np.ndarray,     # (T,)
) -> np.ndarray:
    """Vectorised Moller-Trumbore intersection for R rays against T triangles -> bool (R,)."""
    pvec = np.cross(dirs[:, None, :], e2[None, :, :])  # (R, T, 3)
    det = np.einsum("tk,rtk->rt", e1, pvec)
    non_parallel = np.abs(det) > _DET_EPS
    inv_det = np.where(non_parallel, 1.0 / np.where(non_parallel, det, 1.0), 0.0)

    tvec = origins[:, None, :] - v0[None, :, :]        # (R, T, 3)
    u = np.einsum("rtk,rtk->rt", tvec, pvec) * inv_det
    qvec = np.cross(tvec, e1[None, :, :])              # (R, T, 3)
    v = np.einsum("rk,rtk->rt", dirs, qvec) * inv_det
    t = np.einsum("tk,rtk->rt", e2, qvec) * inv_det

    hit = (
        non_parallel
        & (tri_ids[None, :] != ignore_face[:, None])
        & (u >= -_BARY_EPS)
        & (v >= -_BARY_EPS)
        & (u + v <= 1.0 + _BARY_EPS)
        & (t > t_min[:, None])
        & (t < t_max[:, None])
    )
    return hit.any(axis=1)


def bruteforce_any_hit_before(
    mesh: Mesh,
    origins: np.ndarray,
    dirs: np.ndarray,
    max_dist: np.ndarray,
    ignore_face: np.ndarray,
    *,
    chunk_rays: int = 256,
    counters: dict | None = None,
) -> np.ndarray:
    """Exact O(R * |F|) Moller-Trumbore baseline without spatial indexing."""
    n_rays = len(origins)
    n_faces = len(mesh.faces)
    occluded = np.zeros(n_rays, dtype=bool)
    if counters is not None:
        counters["bvh_node_visits"] = 0
        counters["ray_tri_tests"] = n_rays * n_faces

    if n_rays == 0:
        return occluded

    tris = mesh.vertices[mesh.faces]
    v0 = np.ascontiguousarray(tris[:, 0])
    e1 = np.ascontiguousarray(tris[:, 1] - tris[:, 0])
    e2 = np.ascontiguousarray(tris[:, 2] - tris[:, 0])
    tri_ids = np.arange(n_faces, dtype=np.int64)

    t_min = 1e-6 * np.maximum(1.0, max_dist)
    t_max = max_dist - 1e-5 * np.maximum(1.0, max_dist)

    for start in range(0, n_rays, chunk_rays):
        end = min(n_rays, start + chunk_rays)
        occluded[start:end] = _moller_trumbore_any(
            origins[start:end],
            dirs[start:end],
            t_min[start:end],
            t_max[start:end],
            ignore_face[start:end],
            v0,
            e1,
            e2,
            tri_ids,
        )
    return occluded
