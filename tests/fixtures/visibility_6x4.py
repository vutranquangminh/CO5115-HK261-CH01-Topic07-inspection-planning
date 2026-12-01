"""Hand-computed visibility fixtures shared across geometry/, setcover/, and extensions/."""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

# Optimal cover on the 6x4 proposal example is {A, C} -> column indices [0, 2].
EXPECTED_COVER_6X4 = [0, 2]


def make_visibility_6x4() -> tuple[sp.csr_matrix, np.ndarray]:
    """Return the 6 triangles x 4 viewpoints (A..D) example from the Topic 7 proposal.

    Rows are faces t1..t6, columns are viewpoints A, B, C, D:
        t1: 1 0 0 0
        t2: 1 0 0 1
        t3: 1 1 0 0
        t4: 0 1 1 0
        t5: 0 0 1 1
        t6: 0 0 1 0
    Greedy and ILP both choose {A, C} = [0, 2].
    """
    dense = np.array(
        [
            [1, 0, 0, 0],
            [1, 0, 0, 1],
            [1, 1, 0, 0],
            [0, 1, 1, 0],
            [0, 0, 1, 1],
            [0, 0, 1, 0],
        ],
        dtype=np.int8,
    )
    areas = np.ones(6, dtype=np.float64)
    return sp.csr_matrix(dense), areas


def make_canonical_box_scene():
    """2x2x2 origin-centred box with 6 axis-aligned viewpoints at distance 4 m.

    Each viewpoint looks straight at one face of the cube and sees its 2 triangles.
    """
    from geometry.camera import Camera, direction_to_yaw_pitch
    from geometry.mesh import load_mesh

    mesh = load_mesh("box", target_faces=None)
    positions = np.array(
        [
            [4.0, 0.0, 0.0],
            [-4.0, 0.0, 0.0],
            [0.0, 4.0, 0.0],
            [0.0, -4.0, 0.0],
            [0.0, 0.0, 4.0],
            [0.0, 0.0, -4.0],
        ],
        dtype=np.float64,
    )
    look_dirs = -positions / np.linalg.norm(positions, axis=1, keepdims=True)
    yp = direction_to_yaw_pitch(look_dirs)
    cands = np.hstack([positions, yp])
    cam = Camera(fov_h_deg=90.0, fov_v_deg=60.0, d_min=1.5, d_max=8.0, theta_deg=60.0)
    return mesh, cands, cam
