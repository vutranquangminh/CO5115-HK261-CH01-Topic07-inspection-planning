# Pipeline And Data

**Document version:** 1.1

**Last updated:** 2026-12-21

**Audience:** Every team member

What flows between the modules. The signatures are the frozen ones of [`PLAN.md`](../PLAN.md) section 3; this document
adds the shapes and conventions around them. Items the plan does not settle are listed in section 5, and are decided
by the owner of the module that produces the data.

## 1. The Pipeline

```mermaid
flowchart LR
    M["mesh file"] --> G1["load_mesh<br/>(geometry)"]
    G1 --> G2["generate_candidates<br/>(geometry)"]
    G1 --> G3["visibility_matrix<br/>(geometry)"]
    G2 --> G3
    G3 -- "Vis" --> SC["set_cover<br/>(setcover)"]
    G1 --> V["build_voxels<br/>(routing)"]
    SC -- "S" --> DM["distance_matrix<br/>(routing)"]
    G2 --> DM
    V --> DM
    DM -- "D" --> T["solve_tour<br/>(tsp)"]
    T --> E["evaluate<br/>(experiments)"]
    SC --> E
    G3 --> E
```

Phase 1 chooses the viewpoints, phase 2 orders them. `extensions/` replaces both phases with one joint method and is
evaluated with the same metrics.

## 2. Data Passed Between Stages

| Name | Produced by | Type and shape | Meaning |
|---|---|---|---|
| `mesh` | `load_mesh` | object with `.vertices` (n, 3), `.faces` (m, 3), `.normals` (m, 3), `.areas` (m,) | Triangle mesh, simplified to `target_faces` |
| `cands` | `generate_candidates` | `np.ndarray` (\|V\|, 5) | One candidate viewpoint per row: x, y, z, yaw, pitch |
| `Vis` | `visibility_matrix` | `scipy.sparse.csr_matrix` (\|F\|, \|V\|), 0/1 | `Vis[f, v] = 1` when viewpoint v sees face f |
| `S` | `set_cover` | `list[int]` | Indices of the chosen candidates (columns of `Vis`) |
| `voxels` | `build_voxels` | `VoxelGrid` | Cells the UAV centre must stay out of, inflated by the UAV radius |
| `D` | `distance_matrix` | `np.ndarray` (k, k), k = \|S\| | Collision-free distance between chosen viewpoints; symmetric, zero diagonal, metric-closed |
| `tour` | `solve_tour` | `list[int]` | Order of visit as indices into `D` (0 .. k-1), starting at `start` |

Index conventions:

- Row i of `D` is viewpoint `S[i]`, so position i of a tour is candidate `S[tour[i]]`.
- The tour is closed: its length includes the leg from the last viewpoint back to the first.
- Coverage is weighted by face area, `areas[seen].sum() / areas.sum()`, where a face is seen when any chosen
  feasible viewpoint in the selected set sees it. In the TV4 runner, `tau` targets the area visible from **any
  feasible candidate**, matching the existing TV2 `set_cover` contract (`setcover/README.md` and
  `setcover/instance.py`). The runner removes blocked candidates before ray casting. It reports both
  `coverage` (total area denominator) and `coverage_of_coverable` (visible area denominator). A value of 0.95
  for the latter can coexist with low total coverage. The theory for tau = 100% counts triangles instead (`PLAN.md` section 2).

## 3. Shared Cache

Slow intermediate results are written to `data/cache/` (not committed), so a member can load a file instead of
rerunning someone else's module.

| File | Written by | Content |
|---|---|---|
| `Vis_<mesh>_<seed>.npz` | TV1 | The visibility matrix of one mesh and candidate seed |
| `<run>/<pipeline>/D_<mesh>_<seed>.npy` | TV4 | The distance matrix of the viewpoints chosen for that mesh and seed |

`<mesh>` is the mesh name used in the configs; `<seed>` is the candidate seed. TV4 puts its files under a fingerprinted run directory derived from mesh, candidate, camera and voxel configuration, so it does not overwrite TV1's shared `Vis_<mesh>_<seed>.npz`. The companion `.indices.npy` stores the selected columns of the filtered Vis matrix in D row order.

## 4. Conventions For Every Stage

- **Seeds.** Anything random takes a seed, and the same seed gives the same output. Experiments list their seeds in
  the config.
- **Counters.** Each stage counts its work in language-independent units (rays cast, heap pops, A* nodes expanded,
  2-opt moves) and returns them as counters, so runs can be compared across machines.
- **Failure.** A stage that cannot produce a valid output raises an error with the reason. It does not return a
  partial or silently wrong result.
- **Configuration.** Parameters that change a result (tau, theta, |V|, voxel size, UAV radius, solver options) come
  from the config, never from a constant edited by hand between runs.

## 5. Open Points

| Point | Owner | Status |
|---|---|---|
| Units of `yaw` and `pitch`, and the fields of the camera description `cam` | TV1 | Open |
| How a stage hands back its counters, given that the frozen signatures return only the result | Team | Open |
| The arguments of `evaluate(...)` | TV4 | Open |
| File layout inside `Vis_<mesh>_<seed>.npz` | TV1 | Open |
