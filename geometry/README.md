# geometry (TV1)

Surface mesh loading and QEM simplification, pinhole camera frustum model, candidate
viewpoint generation, and BVH-accelerated visibility matrix construction.

## Frozen Public API (`PLAN.md` section 3)

```python
from geometry import load_mesh, generate_candidates, visibility_matrix

mesh = load_mesh("big_ben", target_faces=400)                # .vertices, .faces, .normals, .areas
cands = generate_candidates(mesh, n=300, seed=0, mode="hybrid")  # (n, 5): x, y, z, yaw, pitch
Vis = visibility_matrix(mesh, cands, {"d_max": 18.0})        # scipy.sparse.csr_matrix (|F|, |V|), 0/1
```

Every stage also accepts `counters: dict | None = None` to report language-independent
work counts (`rays_cast`, `bvh_node_visits`, `ray_tri_tests`, `proposals`, `rejected_inside`,
`collapses`, `heap_pops`).

## Conventions (`docs/03-pipeline-and-data.md` section 5)

- **Pose `(x, y, z, yaw, pitch)`:** world coordinates in metres (`+Z` up), `yaw` in `[-pi, pi]`
  and `pitch` in `[-pi/2, pi/2]` in **radians**. Optical axis:
  `d = (cos(pitch) * cos(yaw), cos(pitch) * sin(yaw), sin(pitch))`.
- **Camera `cam`:** `Camera` instance, `dict`, or `None`. Default rectangular frustum
  `fov_h_deg=90.0`, `fov_v_deg=60.0`, `d_min=1.0`, `d_max=10.0`, `theta_deg=60.0`. A dict that omits `d_min`
  gets `min(1.0, 0.25 * d_max)`. Passing
  `{"fov_deg": 90.0, ...}` selects a symmetric cone frustum.
- **Shared cache (`Vis_<mesh>_<seed>.npz`):** written by `save_visibility_cache(...)` in
  standard SciPy CSR `.npz` layout so `scipy.sparse.load_npz` reads `Vis` directly, while
  `load_visibility_cache(...)` also recovers `cands`, `areas`, and JSON metadata.
- **Inside test and ground:** `is_inside_mesh` uses the generalized winding number (> 0.5 is inside), which works on
  the benchmark STLs although none of them is watertight. Faces need outward normals. `generate_candidates` keeps
  cameras above `z_min`; `"auto"` (default) is the lowest vertex plus `clearance`, the same ground as
  `routing.build_voxels(ground="auto")`. `z_min=None` removes the ground.
- **Coincident faces:** `load_mesh` drops extra copies of a face with the same orientation. Opposite orientations are
  both kept, because a thin wall is inspected from each side (`mbs_3k.stl` has 25 such pairs); coverage counts the area
  of both sides.
- **Bircher helper:** `make_face_sampler(mesh, cam)` returns `sample_fn(face_idx, n, rng)`
  whose rows all pass the four visibility checks on `face_idx`. It returns `k <= n` rows and `k = 0` when no
  such viewpoint was found, so the caller must handle an empty result.

## Commands

```bash
python -m pytest -q tests/test_geometry.py
# density sweep on tuning seeds 100-109: coverable area and set-cover size against candidates per m2 (about 10 minutes)
python -m geometry.study density --config configs/pipeline.yaml --out results/tv1 --seeds 10
# ILP status and coverage of the pipeline config on its reporting seeds (a few minutes)
python -m geometry.study validate --config configs/pipeline.yaml --out results/tv1
# mesh edge defects and the winding-number test on points 5 cm off every face (seconds)
python -m geometry.study inside --config configs/pipeline.yaml --out results/tv1
# scaling, profiling, 30-seed ablation and QEM levels (the ablation reads configs/pipeline.yaml)
python -m geometry.study all --config configs/geometry_study.json --out results/tv1
# the shared Vis_<mesh>_<seed>.npz of the pipeline config, built by experiments.runner.prepare_instance
python -m geometry.study export-cache --config configs/pipeline.yaml
```

`candidates: {density, n, mode}` in `configs/pipeline.yaml` sizes the candidate set as
`max(n, ceil(density * surface area))` (`geometry.candidate_count`) and samples it against the voxel grid of the
same config (`generate_candidates(..., is_free=voxels.is_free)`), so every row of `Vis` is a viewpoint the routing
stage can use.
