"""Stand-in stages so the runner can be exercised without the other modules.

These are test doubles with the frozen signatures, not the project's algorithms: the
visibility model ignores occlusion and the solvers are the simplest thing that returns
the right type. Only ``build_voxels`` and ``distance_matrix`` are the real ones.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import trimesh
from scipy.sparse import csr_matrix

from routing import build_voxels, distance_matrix


def load_mesh(path, target_faces=None):
    mesh = trimesh.creation.box(extents=(4.0, 3.0, 2.0))
    for _ in range(2):
        mesh = mesh.subdivide()
    return SimpleNamespace(vertices=np.asarray(mesh.vertices), faces=np.asarray(mesh.faces),
                           normals=np.asarray(mesh.face_normals), areas=np.asarray(mesh.area_faces))


def generate_candidates(mesh, n, seed, mode):
    rng = np.random.default_rng(seed)
    direction = rng.normal(size=(n, 3))
    xyz = 5.0 * direction / np.linalg.norm(direction, axis=1, keepdims=True)
    return np.hstack([xyz, np.zeros((n, 2))])


def visibility_matrix(mesh, cands, cam):
    centres = mesh.vertices[mesh.faces].mean(axis=1)
    to_cam = cands[None, :, :3] - centres[:, None, :]
    dist = np.linalg.norm(to_cam, axis=2)
    facing = np.einsum("fvk,fk->fv", to_cam, mesh.normals) / dist
    return csr_matrix((facing > 0.5) & (dist <= cam["d_max"]), dtype=np.int8)


def set_cover(Vis, areas, tau, method, counters=None):
    dense = np.asarray(Vis.todense()).astype(bool)
    covered = np.zeros(dense.shape[0], dtype=bool)
    selected = []
    while areas[covered].sum() < tau * areas[dense.any(axis=1)].sum():
        gain = (dense & ~covered[:, None]).T @ areas
        best = int(gain.argmax())
        if gain[best] <= 0:
            break
        selected.append(best)
        covered |= dense[:, best]
    if counters is not None:
        counters["iterations"] = len(selected)
    return selected


def solve_tour(D, method, start=0):
    if method == "identity":
        return list(range(len(D)))
    tour, left = [start], set(range(len(D))) - {start}
    while left:
        nxt = min(left, key=lambda j: D[tour[-1], j])
        tour.append(nxt)
        left.remove(nxt)
    return tour


STAGES = {
    "load_mesh": load_mesh,
    "generate_candidates": generate_candidates,
    "visibility_matrix": visibility_matrix,
    "set_cover": set_cover,
    "build_voxels": build_voxels,
    "distance_matrix": distance_matrix,
    "solve_tour": solve_tour,
}
