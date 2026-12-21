# Benchmark Meshes

Structure models required by `REQUIREMENTS.md` section 2 ("The structure models shipped
with StructuralInspectionPlanner and FC-Planner"), credited per `REQUIREMENTS.md` section 5.

| File | Faces | Extents (m) | Source and attribution |
|---|---:|---|---|
| `BigBen.stl` | 526 | 17.6 x 17.7 x 95.9 | Unmodified ASCII STL from `ethz-asl/StructuralInspectionPlanner` (`request/meshes/BigBen.stl`), Bircher et al., ICRA 2015 / *Autonomous Robots* 2016 |
| `solarPlant.stl` | 278 | 86.7 x 56.3 x 2.4 | Unmodified ASCII STL from `ethz-asl/StructuralInspectionPlanner` (`request/meshes/solarPlant.stl`), Bircher et al., ICRA 2015 / *Autonomous Robots* 2016 |
| `hoa_hakanaia.stl` | 225 | 8.4 x 5.2 x 19.5 | Unmodified ASCII STL from `ethz-asl/StructuralInspectionPlanner` (`request/meshes/hoa_hakanaia.stl`), Bircher et al., ICRA 2015 / *Autonomous Robots* 2016 |
| `mbs_3k.stl` | 2,499 (2,449 after `load_mesh` drops 25 back-to-back face pairs) | 100.8 x 26.3 x 49.1 | Simplified binary STL derived from `MBS.obj` (85,352 faces, Marina Bay Sands) in `HKUST-Aerial-Robotics/FC-Planner` (`FC-Planner/src/hierarchical_coverage_planner/data/mesh/MBS.obj`, GPL-3.0), Feng et al., ICRA 2024 (`arXiv:2309.13882`), decimated with `geometry.mesh.simplify_mesh(..., target_faces=2500)` to keep repository size small |

No algorithm code was copied from either repository; only the benchmark surface meshes
above are used as test and evaluation inputs.
