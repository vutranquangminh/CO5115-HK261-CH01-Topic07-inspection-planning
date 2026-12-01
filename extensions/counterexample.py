"""Two-phase counterexample: the minimum set cover is not the best viewpoint set for a tour.

A building corner has two walls (W1, W2), each split into 3 horizontal bands. A far camera on each
wall (A, C) sees a whole wall, so {A, C} is the unique minimum set cover, but A and C are L apart
and the tour is 2L. Three cameras B1..B3 near the corner each see one band of both walls and sit
eps apart (heights 1.5 + (i-2)*eps, centred on 1.5), so {B1, B2, B3} covers everything with a tour of 4*eps. Solving "cover first, tour
second" is therefore arbitrarily worse than the joint optimum when L / eps is large.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
from scipy import sparse


def corner_instance(L: float = 10.0, eps: float = 0.1, w: float = 3.0) -> SimpleNamespace:
    """Build the corner counterexample (12 faces, 5 candidates, tau = 1).

    Candidates: 0 = A, 1 = C, 2..4 = B1..B3. Returns (mesh, cands, Vis, areas, D, names, tau).
    Raises ValueError unless L > sqrt(2)*w + 2 (the straight segment A-C must miss the building).
    Time and memory O(1): the instance has a fixed size; D is a dense 5 x 5 array.
    """
    if L <= np.sqrt(2.0) * w + 2.0:
        raise ValueError("L must be larger than sqrt(2)*w + 2 so that segment A-C avoids the building")
    verts, faces, normals = [], [], []
    for wall in range(2):  # 0: W1 (plane y=0, normal +y), 1: W2 (plane x=0, normal +x)
        for i in range(3):
            if wall == 0:
                quad = [(-w, 0, i), (0, 0, i), (0, 0, i + 1), (-w, 0, i + 1)]
                normal = (0.0, 1.0, 0.0)
            else:
                quad = [(0, -w, i), (0, 0, i), (0, 0, i + 1), (0, -w, i + 1)]
                normal = (1.0, 0.0, 0.0)
            k = len(verts)
            verts += quad
            faces += [(k, k + 1, k + 2), (k, k + 2, k + 3)]
            normals += [normal, normal]
    mesh = SimpleNamespace(vertices=np.array(verts, dtype=float), faces=np.array(faces, dtype=int),
                           normals=np.array(normals, dtype=float), areas=np.full(12, w * 0.5))

    a = L / np.sqrt(2.0) - w / 2.0
    cands = [(-w / 2.0, a, 1.5, -np.pi / 2.0, 0.0), (a, -w / 2.0, 1.5, np.pi, 0.0)]
    for i in (1, 2, 3):
        z = 1.5 + (i - 2) * eps
        cands.append((1.0, 1.0, z, -3.0 * np.pi / 4.0, np.arctan2(i - 0.5 - z, np.sqrt(2.0))))
    cands = np.array(cands, dtype=float)

    vis = np.zeros((12, 5), dtype=np.int8)
    vis[0:6, 0] = 1
    vis[6:12, 1] = 1
    for i in range(3):
        vis[2 * i:2 * i + 2, 2 + i] = 1
        vis[6 + 2 * i:6 + 2 * i + 2, 2 + i] = 1
    pos = cands[:, :3]
    D = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2)
    return SimpleNamespace(mesh=mesh, cands=cands, Vis=sparse.csr_matrix(vis), areas=mesh.areas.copy(),
                           D=D, names=["A", "C", "B1", "B2", "B3"], tau=1.0)
