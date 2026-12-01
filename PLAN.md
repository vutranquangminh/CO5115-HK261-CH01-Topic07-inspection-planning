# Topic 7: Roles And Timeline

English version of the team plan written by Victor Pham on 08/11/2026. The original (Vietnamese) is
[`docs/team-plan-vi.pdf`](./docs/team-plan-vi.pdf). Assignment and grading: [REQUIREMENTS.md](./REQUIREMENTS.md).

## 1. Situation And Principles

Week 1 has passed and 7 weeks remain (09/11 - 27/12), so the 2D prototype is dropped and all five members code in
parallel from Monday 09/11 on fixtures and stubs.

The internal submission deadline is **Wednesday 23/12/2026**. It assumes the exam schedule is not known yet; if the
final exam is before 26/12, every milestone from week 6 moves earlier by the same amount.

Four principles so that nobody waits for anybody:

1. **Interfaces first, code second.** Function signatures and file formats are agreed and merged before Wednesday
   11/11, and do not change afterwards.
2. **Everyone has fake data to start on.** Set cover runs on a fake visibility matrix, TSP on random points, A* on a
   box. Nobody needs the module in front of them to be finished.
3. **The pipeline runs end to end from week 2.** Every module has a stub that returns the right types. The real one
   replaces it gradually and the pipeline never breaks.
4. **The report is written alongside the code.** Whoever finishes a part writes its report section in the same week.

## 2. Roles

Each member owns one part completely: code, report section and 4-4.5 minutes of video.

| Role | Member | Code | Report (points of REQUIREMENTS section 3) | Video | Reviews PRs of |
|---|---|---|---|---|---|
| TV1: lead, geometry and visibility | Nguyễn Hoàng Việt (`NHViet03`) | `geometry/`: load and simplify the mesh, camera frustum, candidates (normal-offset + uniform), batch ray casting to the matrix `Vis` | Problem model; ray casting complexity with a BVH (3); ablation of candidate generation (5); assembles the report | The problem, the four visibility checks, the view region of one viewpoint | TV5 |
| TV2: set cover | Phạm Thành Đạt (`datpham-devops`) | `setcover/`: greedy, lazy greedy (heap), ILP partial cover (variables x_v, y_f), LP relaxation (GLOP / HiGHS) | NP-hardness from Vertex Cover; proof of H(n) for tau = 100% (1-3); gap greedy vs ILP / LP (6); ablation of tau, theta, \|V\| (5) | Lazy greedy, the ILP model, the ln n + 1 proof, phase 1 gap | TV1 |
| TV3: TSP and Bircher reproduction | Thiều Huy Hoàng (`hoangthieu-bk`) | `tsp/`: NN, 2-opt with neighbour lists, Held-Karp (n <= 15), double-tree, Christofides, LKH-3 wrapper; `bircher/`: resampling loop | Metric TSP, reduction from Hamiltonian Cycle (weights 1 / 2); bounds 2 and 1.5; 2-opt O(n^2) per pass (1-3); phase 2 gap (6); comparison with Bircher 2016 | 2-opt removing crossings, NN vs 2-opt vs LKH vs Held-Karp, the Bircher loop | TV2 |
| TV4: distances and experiment infrastructure | Vũ Trần Quang Minh (`vutranquangminh`) | `routing/`: voxel grid inflated by the UAV radius, k-source Dijkstra / A*, metric closure (Floyd-Warshall); `experiments/`: 30-seed runner, statistics, plots | A* correctness and complexity; why the metric closure is needed; log-log, profiling, Wilcoxon + Holm (4) | Collision-free distance matrix, scaling plots, statistical tests | TV3 |
| TV5: two-phase theory and extension (+1) | Tiến Trần (Alan) (`TrNgTien`) | `extensions/`: distance-aware greedy, GA or ACO choosing viewpoints and tour jointly; `viz/`: coverage and tour animation | The joint problem and TSPN, counterexample for the two-phase split (1); extension results; related work (FC-Planner) | Why two phases lose optimality, the extension algorithm, flight animation | TV4 |

Why it is split this way:

- **Bircher belongs to TV3.** The assignment lists Bircher 2016 as the main method to reproduce, not as an extension.
  Its loop calls LKH and optimises the tour, so it sits next to the TSP code. The bonus is the joint GA / ACO (or the
  FC-Planner skeleton if time allows).
- **TV4 builds the voxel grid.** With the voxels in `geometry/`, TV4 would wait for TV1. TV4 voxelises the mesh
  directly, which takes that work off TV1's critical path.
- **TV1 gets lighter towards the end.** Geometry has to be finished first (weeks 2-4). From week 6 TV1 assembles the
  report and reruns everything from the README on a clean machine.
- **TV5 carries less.** Only distance-aware greedy, one joint metaheuristic and the animation, which the whole team
  needs for the video.
- **Reviews go in a ring.** The reviewer is always the member who consumes that module's output, so an interface
  mistake is caught immediately.

Technical decisions that go into the config and the report:

- The theory proves H(n) for tau = 100%, counting triangles. Experiments also run tau in {90, 95, 98}% weighted by
  area.
- The distance matrix always goes through the metric closure before it reaches the TSP.
- The LP relaxation is solved with GLOP or HiGHS, not CP-SAT. The gap to the LP bound is reported as an upper bound of
  the real gap.

## 3. Interfaces, Fixtures And Stubs

TV1 merges `interfaces.py`, `tests/fixtures/` and the stubs. From then on
`python run.py --config configs/smoke.yaml` runs the whole pipeline, even while the results are fake.

```python
# geometry/ (TV1)
load_mesh(path, target_faces) -> Mesh                  # .vertices, .faces, .normals, .areas
generate_candidates(mesh, n, seed, mode) -> np.ndarray # (n, 5): x, y, z, yaw, pitch
visibility_matrix(mesh, cands, cam) -> scipy.sparse.csr_matrix  # (|F|, |V|), 0/1

# setcover/ (TV2)
set_cover(Vis, areas, tau, method) -> list[int]        # method: greedy | lazy | ilp | lp

# routing/ (TV4)
build_voxels(mesh, res, inflate) -> VoxelGrid
distance_matrix(points, voxels) -> np.ndarray          # (k, k), after the metric closure

# tsp/ (TV3)
solve_tour(D, method, start=0) -> list[int]            # method: nn | 2opt | lkh | heldkarp | christofides

# experiments/ (TV4)
evaluate(...) -> dict  # coverage, n_viewpoints, tour_length, time_per_phase, peak_mem, counters
```

Each function also counts language-independent quantities (rays cast, heap pops, A* nodes expanded, 2-opt moves) and
returns them in `counters`.

What each member uses while waiting for real input:

| Module | Real input comes from | Used meanwhile | Real input from |
|---|---|---|---|
| Set cover (TV2) | `Vis` of TV1 | The 6 triangles x 4 viewpoints table from Viet's proposal (answer {A, C}); a random sparse 2,000 x 5,000 matrix | Friday 20/11 |
| TSP (TV3) | `D` of TV4 | Uniform random points in a cube with Euclidean distances; small TSPLIB instances with known optima | Friday 20/11 |
| Distances (TV4) | Mesh of TV1, set S of TV2 | A box and an L-shaped house built with `trimesh.creation`; random points outside the object | No waiting |
| Extension (TV5) | `Vis` + `D` | The same fixtures as TV2 and TV3; the geometric counterexample on paper first | Friday 20/11 |
| Geometry (TV1) | Nobody | A box with known answers for the unit tests | No waiting |

TV1 writes `Vis_<mesh>_<seed>.npz` and TV4 writes `D_<mesh>_<seed>.npy` into the shared `data/cache/`, so others load
a file instead of rerunning someone else's module.

## 4. Timeline

Core code is merged before **29/11**, code freezes on **13/12**, and from then until submission only the report, the
video and the reproduction run remain.

| Milestone | Date |
|---|---|
| Interfaces agreed | 11/11 |
| Real `Vis` and `D` available | 20/11 |
| All solvers and gaps | 29/11 |
| Code freeze | 13/12 |
| Report and video finished | 20/12 |
| Internal submission | 23/12 |

| Week | TV1: geometry | TV2: set cover | TV3: TSP, Bircher | TV4: distances, experiments | TV5: extension |
|---|---|---|---|---|---|
| W2 (09-15/11) | Repo, `interfaces.py`, fixtures, stubs; load mesh, camera, the four checks on a box | Greedy + lazy greedy on fixtures; unit test gives {A, C}; draft of the NP-hardness reduction | NN + 2-opt on random points; Held-Karp n <= 15; check against TSPLIB | Voxelise the box and the L house; inflate by the UAV radius; k-source Dijkstra; metric closure | Read Bircher and FC-Planner; build the two-phase counterexample; draft the joint problem and TSPN definitions |
| W3 (16-22/11) | Batch ray casting, normal-offset + uniform candidates; write `Vis` for 3 synthetic meshes | ILP partial cover (x_v, y_f) with OR-Tools; draft of the H(n) proof | 2-opt with neighbour lists; double-tree; draft of the bounds 2 and 1.5 | Run on the real S, write `D`; runner reads a config, fixes seeds, measures peak memory | Distance-aware greedy on fixtures; write the two-phase theory section |
| W4 (23-29/11) | Simplify 2 real meshes to 5-6 levels; profile ray casting | LP relaxation (GLOP / HiGHS); gap greedy vs ILP on meshes <= 500 faces | LKH-3 wrapper, Christofides; gap vs Held-Karp; first Bircher version | Trial run of 4 pipelines x meshes x 5 seeds; log-log script | First GA or ACO on a small mesh |
| W5 (30/11-06/12) | Ablation of the sampling strategy and of \|V\| | Ablation of tau and theta | Bircher complete, compared with the paper's numbers | All 30 seeds; Wilcoxon + Holm | Tune GA / ACO on the tuning meshes; tour animation |
| W6 (07-13/12) | Start assembling the LaTeX; fix bugs | Set cover section finished | TSP and Bircher sections finished | Final log-log plots and profiling; experiments section finished | Extension section finished; coverage animation for the team |
| W7 (14-20/12) | Rerun from the README on a clean machine; record own video part | Record own video part | Record own video part | Regenerate every table and plot with one command; record video | Record video; join the full 21-23 minute video |
| W8 (21-23/12) | Appendix (contribution %, AI declaration); submit to the LMS on 23/12 | Cross-review the report | Cross-review the report | Cross-review the report | Check that the presenter's name is on screen |

## 5. Meetings And Rules When Behind

The team meets online for 15 minutes twice a week, Wednesday evening and Sunday afternoon. Each member answers three
questions: what did I merge, what will I merge before the next meeting, what is blocking me.

- **Definition of done:** merged into `main` through a PR, unit tests pass, and 1-2 draft paragraphs in `report/`.
- **More than 3 days behind a milestone:** say so at the next meeting. Everyone keeps using the stub or the old cache
  file. The team lead decides what to cut, rather than letting the whole team wait.
- **Order of cuts when time is short:** Christofides, then GA / ACO (keep distance-aware greedy), then the largest
  real mesh. Never cut the minimum requirements, the 30 runs, the statistical tests or the optimality gap.
- **Frozen interfaces do not change after 11/11.** If one has to, the person changing it updates every call site in
  the same PR.
- **Each member commits with their own account, on their own branch.** The commit history is checked against the
  contribution percentages, so nobody pushes for someone else.

## 6. Open Questions

| Question | Status |
|---|---|
| Exact date of the final exam, to confirm the internal deadline | Open |
| Whose GitHub repository the team shares, and who is admin | This repository, admin `vutranquangminh` |
| Which 2 real meshes to take from StructuralInspectionPlanner and FC-Planner | Open |
