# Inspection planning for a UAV (CO5115, Topic 7)

A UAV with a camera has to see the whole surface of a 3D structure. This repository plans that flight in two phases.
Set cover chooses few viewpoints that together see the surface. A travelling salesman tour then joins them along
collision-free paths. Both problems are NP-hard. The repository also has methods that solve the two together.

Group project for **Advanced Algorithms (CO5115)**, semester HK261, class CH01, MSc Computer Science, HCMUT.

## Results

The table shows medians over 30 candidate seeds at a coverage target of 95% of the coverable area. Lengths are closed
tours in metres.

| Mesh | Viewpoints, greedy / ILP | Tour, greedy + 2-opt | Tour, ILP + LKH | Coverage of mesh, ILP (%) | Overlap, greedy / ILP (%) | Flight time, ILP + LKH (s) |
|---|---:|---:|---:|---:|---:|---:|
| `hoa_hakanaia` | 14 / 13 | 120.0 | 113.3 | 94.7 | 38.4 / 24.2 | 57 |
| `BigBen` | 80 / 73 | 671.0 | 620.3 | 94.6 | 25.9 / 17.3 | 310 |
| `solarPlant` | 39 / 35.5 | 384.9 | 358.5 | 94.6 | 26.0 / 17.8 | 179 |
| `mbs_3k` | 150 / 139 | 1122.0 | 1044.9 | 89.6 | 31.8 / 21.5 | 531 |

Every number above comes from [report/data/pipeline/summary.csv](report/data/pipeline/summary.csv). The Wilcoxon tests
are in [report/data/pipeline/tests.csv](report/data/pipeline/tests.csv).

### Against FC-Planner on Marina Bay Sands

| Source | Coverage (%) | Viewpoints | Path (m) | Flight time (s) | Computation (s) |
|---|---:|---:|---:|---:|---:|
| FC-Planner, Table I of the paper | 94.0 | 185 | 1396.2 | 1178.5 | 0.95 |
| This repository, ILP + LKH, median of 30 seeds | 94.1 | 141 | 1041.8 | 529.7 | 24.7 |

**Do not read this table as "better than FC-Planner".** The setup copies the camera, range, and speed limits of the paper,
but these differences remain:

- The mesh is decimated from 85,352 to 2,499 faces, and a face counts as seen when its centroid is seen.
- The paper does not define its coverage measure.
- No incidence limit applies here, so grazing views count.
- The launch file of FC-Planner sets a 3 m safe radius. The margin here is about 2 m.
- The flight time here ignores acceleration. The paper reports the time of an executed trajectory.
- The paper ran on an Intel i9-13900K and computes a plan about 25 times faster.

## Set up

You need Python 3.10 or newer, `git`, `make`, and a C compiler. CI runs Python 3.12. The reported numbers used
Python 3.14.7 with the versions in [requirements-lock.txt](requirements-lock.txt).

Run these commands from the repository root:

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
make lkh
make test
```

`make lkh` downloads LKH-3 into `.local/` and builds it. The `Makefile` then finds it, so you do not set `LKH_BIN`.
To call a script directly, run `export LKH_BIN="$PWD/.local/LKH3/LKH"` first. Without LKH-3, three tests are skipped.
On Windows, follow [tsp/README.md](tsp/README.md).

To install the exact versions behind the reported numbers, use `requirements-lock.txt` in place of `requirements.txt`.

## Run a short check

```bash
make demo-pipeline SEEDS=1   # the four pipelines on the four meshes, about half a minute
make demo-viz                # flight animation on BigBen
```

The tables go to `results/pipeline_demo/`. `make demo PART=all` runs the live demo of the video, and `make serve` opens
the 3D viewer.

## Reproduce every result

```bash
make reproduce
```

The command runs the targets below in order. You can also run one target alone. Each target writes to `results/`, which
git ignores. `make collect` then copies the tables to [report/data/](report/data/README.md).

| Target | What it produces | Output folder | Report notes | Time |
|---|---|---|---|---|
| `make test` | Unit tests of every module | | | 15 s |
| `make repro-geometry` | Density choice, scaling, profiling, sampling ablation, mesh simplification | `results/tv1/` | [01](report/01-geometry-notes.md) | 14 min |
| `make repro-setcover` | Greedy, lazy, ILP, and LP gaps, ablation, scaling, pruning | `results/tv2/` | [03](report/03-setcover-notes.md) | 12 min |
| `make repro-tsp` | Gaps to Held–Karp and TSPLIB, scaling, tours on routed distances | `results/tv3/` | [02](report/02-tsp-bircher-notes.md) | 33 min |
| `make repro-routing` | Dijkstra against A*, voxel resolution, profile, scaling | `results/routing_study/`, `results/scaling/` | [04](report/04-routing-notes.md) | 17 min |
| `make repro-joint` | Joint methods against the two-phase pipeline, figures, animations | `results/tv5*/`, `report/figures/tv5/` | [05](report/05-joint-problem-notes.md) | 50 min |
| `make repro-pipeline` | Four pipelines on four meshes, and the FC-Planner comparison | `results/pipeline/`, `results/fcplanner_mbs/` | [04](report/04-routing-notes.md) | 31 min |
| `make repro-bircher` | Bircher loop against two phases on BigBen, 30 seeds | `results/tv3/bigben/` | [02](report/02-tsp-bircher-notes.md) | Several hours |

`repro-bircher` computes eight 526 by 526 distance matrices per seed. It keeps each finished seed, so you can stop it
and start it again.

The times are from an Apple M5 Pro with 18 cores and 48 GB of RAM. Some targets ran at the same time, so read the
times as estimates. `WORKERS` sets the processes of the parallel studies (default 6).

`repro-pipeline` uses one process by default, because it measures the computation time of each stage. Set
`PIPELINE_WORKERS=6` to finish sooner, and then do not quote its times.

## How the pipeline works

| Stage | Code | Written by the team | From a library |
|---|---|---|---|
| Load and simplify the mesh | `geometry/mesh.py` | QEM simplification | STL and OBJ reading (trimesh) |
| Sample viewpoints and test visibility | `geometry/` | Sampling, SAH-BVH, Möller–Trumbore, winding number | None |
| Choose viewpoints | `setcover/` | Greedy, incremental and lazy greedy, pruning, ILP model, LP rounding | ILP and LP solver (HiGHS through `scipy.optimize.milp`) |
| Compute flight distances | `routing/` | Voxel grid, Dijkstra, A*, string pulling, Floyd–Warshall closure | Distance transform and hole filling (`scipy.ndimage`) |
| Order the viewpoints | `tsp/` | Nearest neighbour, 2-opt, Held–Karp, double-tree and Christofides assembly | Spanning tree (SciPy), matching and Euler circuit (networkx), LKH-3 as the reference |
| Choose and order together | `extensions/` | Distance-aware greedy, MAX-MIN ant system, exact subset DP | LKH-3 as the reference |

The settings of the main experiment are in [configs/pipeline.yaml](configs/pipeline.yaml). The runner is
[experiments/runner.py](experiments/runner.py). Each module folder has a README with its interface and options.

### Metrics

The assignment lists these metrics for coverage path planning. `runs.csv` of the pipeline has one column per metric.

| Metric | Column | Definition |
|---|---|---|
| Coverage | `coverage`, `coverage_of_coverable` | Area share of the mesh, and of the area that at least one candidate sees |
| Path length | `tour_length` | Length of the closed collision-free tour, in metres |
| Turns | `n_turns`, `turn_angle_deg` | Heading changes above 45°, and the sum of all heading changes |
| Overlap | `overlap` | Area share of the seen surface that two or more viewpoints see |
| Completion time | `flight_time_s` | Per leg, the slower of flying at 2 m/s and yawing at 1 rad/s. It ignores acceleration and hover |
| Computation time | `time_total`, `time_*` | Wall-clock seconds, total and per stage |

## Experiment rules

- Seeds are fixed. The main experiment uses candidate seeds 0 to 29.
- Parameters are tuned apart from the reported runs. The candidate density uses seeds 100 to 109. The joint methods
  tune on `hoa_hakanaia` and report on the other three meshes.
- Comparisons use paired Wilcoxon signed-rank tests with Holm correction.
- Optimality gaps use the ILP for set cover, Held–Karp for small tours, and subset DP for the joint problem.
- The pipeline, geometry, set cover, and joint studies write `env.json` with the hardware and the library versions.
  The TSP studies print the same facts to the console.

## Limits

- A face counts as visible when the camera sees its centroid.
- Routing uses 2 m voxels. The path is free in the voxel model, which does not prove clearance on the mesh.
- `bircher/` is a sampling variant of Bircher et al. (2016), not the constrained optimisation of the paper.
- The comparison with FC-Planner uses a decimated mesh and a different coverage measure. The settings are in
  [configs/fcplanner_mbs.yaml](configs/fcplanner_mbs.yaml).

## Benchmarks, third-party code, and AI use

- The meshes come from [StructuralInspectionPlanner](https://github.com/ethz-asl/StructuralInspectionPlanner) (Bircher
  et al.) and [FC-Planner](https://github.com/HKUST-Aerial-Robotics/FC-Planner) (Feng et al.). Details are in
  [data/meshes/README.md](data/meshes/README.md). No algorithm code was copied from either project.
- [LKH-3](http://webhotel4.ruc.dk/~keld/research/LKH-3/) is by Keld Helsgaun and is used as a reference solver only.
  `make lkh` builds the [c4v4/LKH3 mirror](https://github.com/c4v4/LKH3) without its custom code.
- `tests/fixtures/tsplib/` holds `eil51` and `berlin52` from TSPLIB.
- The team used AI tools. [docs/ai-usage.md](docs/ai-usage.md) records the tools and their scope.

## Team

| Role | Member | GitHub | Modules | Report and video |
|---|---|---|---|---|
| TV1, team lead | Nguyễn Hoàng Việt | `NHViet03` | `geometry/` | Problem model, visibility, ray casting, report assembly |
| TV2 | Phạm Thành Đạt | `datpham-devops` | `setcover/` | Set cover, hardness, H(n) proof, gap against ILP and LP |
| TV3 | Thiều Huy Hoàng | `hoangthieu-bk` | `tsp/`, `bircher/` | TSP bounds 2 and 1.5, 2-opt, gap, Bircher 2016 |
| TV4 | Vũ Trần Quang Minh | `vutranquangminh` | `routing/`, `experiments/` | Collision-free distances, scaling, statistical tests |
| TV5 | Tiến Trần (Alan) | `TrNgTien` | `extensions/`, `viz/` | Two-phase theory, joint methods, animation |

## Repository documents

- [REQUIREMENTS.md](REQUIREMENTS.md): the assignment, deliverables, and grading.
- [PLAN.md](PLAN.md): roles, interfaces, and timeline.
- [AGENTS.md](AGENTS.md): how to work in this repository.
- [docs/00-index.md](docs/00-index.md): every other document.
- [Report draft](https://docs.google.com/document/d/1xNC5m16k3KUtprLg7my9t1O7X8L_QAO_AR5QtOYWm50/edit), one tab per member.
