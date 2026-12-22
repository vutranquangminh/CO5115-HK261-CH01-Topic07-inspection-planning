"""TV1 geometry and visibility module (PLAN.md section 3).

Frozen functions:
    load_mesh(path, target_faces=None) -> Mesh
    generate_candidates(mesh, n, seed, mode="normal") -> np.ndarray
    visibility_matrix(mesh, cands, cam) -> scipy.sparse.csr_matrix
"""
from .bvh import BVH, bruteforce_any_hit_before
from .cache import load_visibility_cache, save_visibility_cache, visibility_cache_path
from .camera import Camera, camera_basis, direction_to_yaw_pitch, yaw_pitch_to_direction
from .candidates import candidate_count, generate_candidates, is_inside_mesh, make_face_sampler
from .mesh import Mesh, load_mesh, simplify_mesh, write_binary_stl
from .visibility import visibility_matrix

__all__ = [
    "BVH",
    "Camera",
    "Mesh",
    "bruteforce_any_hit_before",
    "candidate_count",
    "camera_basis",
    "direction_to_yaw_pitch",
    "generate_candidates",
    "is_inside_mesh",
    "load_mesh",
    "load_visibility_cache",
    "make_face_sampler",
    "save_visibility_cache",
    "simplify_mesh",
    "visibility_cache_path",
    "visibility_matrix",
    "write_binary_stl",
    "yaw_pitch_to_direction",
]
