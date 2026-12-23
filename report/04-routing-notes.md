# TV4 · Routing and experiments

Draft for sections 4 and 5, 21 December 2026. Vũ Trần Quang Minh.

## From a mesh to a distance matrix

Surface samples spaced at most half a cell apart mark occupied voxels. Exterior
flood filling alone leaks through openings in the benchmark meshes. We retain
closed interiors and also count surface runs along each of six axial rays.
Four odd votes classify a voxel as interior. This fills an open tower when both
horizontal axes cross opposite walls. It can misclassify a concavity or a large
opening. It does not prove that every face of a damaged mesh is correctly classified.

For radius r > 0 and cell width h, we block centre distances up to r + √3 h / 2
from solid cells. Conservative mode uses r + √3 h. We exclude cells whose lower
z face falls below the lowest mesh vertex plus r. After inflation, we fill pockets
unreachable from the exterior under the same 26-neighbour connectivity as the
search. The runner rejects invalid cameras before computing visibility. These
are grid-model distances. A real flight would still need continuous clearance checks.

On BigBen, `build_voxels(load_mesh("data/meshes/BigBen.stl"), 0.5, 0.4)`
marked 20,222 surface cells and 116,375 solid cells including the interior.
Inflation added 24,519 cells before clipping against the ground. This diagnostic
uses a finer resolution than the integrated study.

At the integrated setting, the effective obstacle margin is
`inflate + sqrt(3) * res / 2 = 0.4 + sqrt(3) * 2 / 2 = 2.13 m`.
`python -m experiments.voxel_diagnostic data/meshes/BigBen.stl --res 2.0`
compared the six-ray vote with generalized winding number at cell centres. Of
6,519 reference-free, non-surface centres, 36 (0.55%) were marked solid by the
four-vote rule. This is a false-positive check on one mesh; it does not measure
missed interior cells.

For sorted axis differences x ≥ y ≥ z, the obstacle-free distance in grid units
is (x − y) + √2 (y − z) + √3 z. The first z moves can follow three axes,
then y − z moves follow two, then x − y follow one. Its triangle inequality
implies consistency on every remaining edge after obstacle removal. A* can
therefore stop when it settles the target. On N free cells, bounded degree gives
O(N log N) worst-case search time and O(N) memory per search. For k cameras
we can run Dijkstra from each source in O(k N log N), or A* for each pair in
O(k² N log N), excluding line-of-sight checks and smoothing.

String pulling shortens grid paths but different pairs can take inconsistent
shortcuts. Floyd–Warshall replaces any longer direct entry with the cost of
a shorter chain through other cameras, using O(k³) time and O(k²) matrix space.
It leaves a metric matrix unchanged. The resulting distance can represent several
legs, so it cannot be interpreted as a straight flight segment.

## Discretisation check

Run `python -c 'from experiments.routing_study import cube_errors; print(cube_errors())'`.
For a 2 m cube centred at the origin and endpoints (±3, 0, 0), the zero-radius
continuous optimum is 2 + 2√5 m. Relative excess over this optimum was as follows.

| Cell width | Grid path | Smoothed path |
|---|---:|---:|
| 0.5 m | 25.29% | 4.31% |
| 0.25 m | 15.40% | 1.94% |
| 0.125 m | 10.45% | 0.92% |

These are deterministic checks on a cube. The error on a benchmark structure
depends on its openings, local curvature and camera locations.

### Grid-resolution ablation

`python -m experiments.voxel_ablation hoa_hakanaia --seeds 5` uses the same five
candidate seeds, greedy + 2-opt, and 150 initial candidates at each resolution.
The median number rejected by the grid and median coverage were:

| Cell width | Effective margin | Rejected candidates | Total coverage | Coverable coverage |
|---:|---:|---:|---:|---:|
| 2.0 m | 2.13 m | 55 | 94.45% | 95.99% |
| 1.0 m | 1.27 m | 23 | 94.83% | 95.97% |
| 0.5 m | 0.83 m | 7 | 95.27% | 95.53% |

All 15 runs met the 95% coverable-area target. The drop in rejected candidates
tracks the smaller voxel margin. Five seeds on one mesh are a diagnostic, not
a resolution recommendation for every structure.

## Integrated study

Run `make pipeline` with Python 3.12 and LKH-3 as described in the README.
The experiment uses the four original repository STL files, 0.2 normal-offset
candidates per m² with a minimum of 150 per seed, a 90° × 60° camera, 1–12 m range and a 60° incidence limit.
The 2 m grid trades resolution for tractable searches. We use the 0.4 m UAV radius,
A* and smoothing. The fixed configuration is in `configs/pipeline.yaml`.

Each candidate seed 0–29 defines a different instance. Greedy and ILP share
the filtered candidate pool. NN + 2-opt and LKH share the same distance matrix
for a given selection. LKH uses seed + 1, one run and at most 100 trials.
NN + 2-opt has a 10,000-round cap. Each cover or tour solver has a 60 s
acceptance budget. This design measures variation across candidate sets.
It does not isolate LKH variance on a single fixed distance matrix.

The requested 95% applies to the area visible to at least one feasible camera.
We separately measure covered area divided by total mesh area. Missing faces
from camera generation or filtering cap that second measure.

Pairwise tests join by mesh and seed. Zero differences are dropped before ranking.
We use exact two-sided signed-rank probabilities with tied midranks and Holm
correction across the six pipeline pairs for each mesh and metric. Holm orders
the raw probabilities and uses successively smaller family sizes, unlike the
fixed Bonferroni multiplier. Five nonzero pairs permit a minimum two-sided
p-value of 0.0625, even if another 25 pairs are equal.

### Observations on the four meshes

The run of 24/12/2026 used an Apple M5 Pro with 48 GB RAM, Python 3.14.7, NumPy 2.5.5 and SciPy 1.18.1, one
process, on `4eb3c13` plus the metric and budget changes of the branch that added this table. It completed all 480
combinations. The coverage, camera and length medians equal those of the run of 23/12 on an Apple M2 (issue #22). Each cell below is the median
[Q1, Q3] over the same 30 seeds for every pipeline on that mesh.
All 480 rows met the target; `exclusions.csv` contains only its header.
Each of the 48 comparisons had 30 shared seeds before removing ties.

| Mesh | Pipeline | Total coverage (%) | Coverage of coverable area (%) | Cameras | Closed length (m) |
|---|---|---:|---:|---:|---:|
| hoa_hakanaia | greedy+2opt | 94.88 [94.42, 95.50] | 95.71 [95.32, 96.06] | 14.00 [14.00, 15.00] | 119.99 [116.07, 125.29] |
| hoa_hakanaia | greedy+lkh | 94.88 [94.42, 95.50] | 95.71 [95.32, 96.06] | 14.00 [14.00, 15.00] | 117.82 [113.81, 120.55] |
| hoa_hakanaia | ilp+2opt | 94.70 [94.33, 95.06] | 95.36 [95.21, 95.74] | 13.00 [13.00, 13.00] | 118.33 [112.83, 121.14] |
| hoa_hakanaia | ilp+lkh | 94.70 [94.33, 95.06] | 95.36 [95.21, 95.74] | 13.00 [13.00, 13.00] | 113.28 [110.52, 117.11] |
| BigBen | greedy+2opt | 94.73 [94.57, 94.90] | 95.15 [95.10, 95.23] | 80.00 [77.25, 81.00] | 670.96 [652.91, 681.50] |
| BigBen | greedy+lkh | 94.73 [94.57, 94.90] | 95.15 [95.10, 95.23] | 80.00 [77.25, 81.00] | 637.84 [628.37, 650.17] |
| BigBen | ilp+2opt | 94.64 [94.44, 94.85] | 95.04 [95.02, 95.08] | 73.00 [72.00, 74.00] | 650.93 [637.17, 660.04] |
| BigBen | ilp+lkh | 94.64 [94.44, 94.85] | 95.04 [95.02, 95.08] | 73.00 [72.00, 74.00] | 620.28 [607.27, 628.06] |
| solarPlant | greedy+2opt | 94.61 [93.89, 95.33] | 95.56 [95.29, 95.65] | 39.00 [37.00, 40.75] | 384.88 [370.36, 395.97] |
| solarPlant | greedy+lkh | 94.61 [93.89, 95.33] | 95.56 [95.29, 95.65] | 39.00 [37.00, 40.75] | 371.04 [356.89, 383.50] |
| solarPlant | ilp+2opt | 94.60 [94.24, 95.32] | 95.33 [95.29, 95.63] | 35.50 [35.00, 36.75] | 371.85 [360.75, 384.52] |
| solarPlant | ilp+lkh | 94.60 [94.24, 95.32] | 95.33 [95.29, 95.63] | 35.50 [35.00, 36.75] | 358.45 [346.34, 371.11] |
| mbs_3k | greedy+2opt | 89.53 [89.28, 89.95] | 95.03 [95.02, 95.09] | 150.00 [148.25, 154.00] | 1122.00 [1106.64, 1147.00] |
| mbs_3k | greedy+lkh | 89.53 [89.28, 89.95] | 95.03 [95.02, 95.09] | 150.00 [148.25, 154.00] | 1069.04 [1056.24, 1085.67] |
| mbs_3k | ilp+2opt | 89.60 [89.31, 89.96] | 95.03 [95.01, 95.06] | 139.00 [137.00, 141.75] | 1091.29 [1070.38, 1102.78] |
| mbs_3k | ilp+lkh | 89.60 [89.31, 89.96] | 95.03 [95.01, 95.06] | 139.00 [137.00, 141.75] | 1044.92 [1025.44, 1051.16] |

On mbs_3k, greedy + 2-opt reached a median 95.03% of coverable area and
89.53% of total area. A tour solver can reorder the selected cameras but cannot
recover unobserved faces. These measurements alone cannot distinguish geometric
occlusion from loss due to sampling or voxelisation.

The runner recorded native process and child RSS separately in `env.json`; Python
tracing was off. The 60 s setting is an acceptance cap per set-cover and tour stage, not an interruptible shared time
budget: ILP and LKH receive native limits, while greedy and 2-opt are checked after returning. The slowest ILP call
took 5.49 s:

| Solver stage | Calls | Median [Q1, Q3] (ms) | Maximum (ms) |
|---|---:|---:|---:|
| Greedy set cover | 240 | 1.78 [0.74, 2.98] | 6.25 |
| ILP set cover | 240 | 251.67 [79.02, 773.33] | 5488.40 |
| NN + 2-opt | 240 | 0.66 [0.33, 1.36] | 3.11 |
| LKH | 240 | 20.15 [16.39, 33.05] | 134.41 |

The greedy and ILP rows count each cover twice, because both tour solvers record
the time of the same cover: 120 distinct covers each.

### Coverage path metrics

Same run. Overlap is the area share of the seen surface that two or more cameras see. A turn is a heading change above
45 degrees on the flown path. Flight time takes, per leg, the slower of 2 m/s and 1 rad/s of yaw, without acceleration
or hover. The definitions are in `experiments/README.md`.

| Mesh | Pipeline | Overlap (%) | Turns | Turn angle (deg) | Flight time (s) | Computation (s) |
|---|---|---:|---:|---:|---:|---:|
| hoa_hakanaia | greedy+2opt | 38.4 [32.3, 43.0] | 13.0 [12.0, 14.0] | 1262 [1141, 1354] | 60.0 [58.0, 62.6] | 0.02 [0.02, 0.02] |
| hoa_hakanaia | greedy+lkh | 38.4 [32.3, 43.0] | 13.0 [12.0, 13.0] | 1239 [1127, 1324] | 58.9 [56.9, 60.3] | 0.03 [0.03, 0.03] |
| hoa_hakanaia | ilp+2opt | 24.2 [21.5, 27.3] | 12.0 [11.0, 13.0] | 1142 [1039, 1212] | 59.2 [56.4, 60.6] | 0.10 [0.08, 0.22] |
| hoa_hakanaia | ilp+lkh | 24.2 [21.5, 27.3] | 12.0 [10.0, 12.0] | 1093 [994, 1167] | 56.6 [55.3, 58.6] | 0.12 [0.10, 0.24] |
| BigBen | greedy+2opt | 25.9 [24.0, 28.2] | 61.5 [57.0, 64.0] | 5837 [5628, 6150] | 335.5 [326.5, 340.7] | 1.09 [1.06, 1.16] |
| BigBen | greedy+lkh | 25.9 [24.0, 28.2] | 62.0 [58.0, 64.8] | 5808 [5660, 6174] | 318.9 [314.2, 325.1] | 1.12 [1.08, 1.19] |
| BigBen | ilp+2opt | 17.3 [16.4, 18.4] | 52.0 [49.5, 56.0] | 5243 [4950, 5557] | 325.5 [318.6, 330.0] | 1.42 [1.27, 1.53] |
| BigBen | ilp+lkh | 17.3 [16.4, 18.4] | 52.0 [47.2, 55.0] | 5251 [4843, 5372] | 310.1 [303.6, 314.0] | 1.44 [1.29, 1.55] |
| solarPlant | greedy+2opt | 26.0 [23.8, 28.5] | 52.0 [48.0, 57.8] | 5676 [5074, 6212] | 192.4 [185.3, 198.2] | 0.10 [0.08, 0.11] |
| solarPlant | greedy+lkh | 26.0 [23.8, 28.5] | 52.5 [50.2, 57.0] | 5794 [5333, 5997] | 185.8 [178.4, 191.8] | 0.11 [0.10, 0.12] |
| solarPlant | ilp+2opt | 17.8 [15.3, 19.5] | 47.5 [44.0, 55.2] | 5128 [4827, 5808] | 185.9 [180.4, 192.3] | 0.14 [0.13, 0.20] |
| solarPlant | ilp+lkh | 17.8 [15.3, 19.5] | 48.0 [45.2, 54.0] | 5177 [4643, 5834] | 179.2 [173.2, 185.6] | 0.16 [0.14, 0.21] |
| mbs_3k | greedy+2opt | 31.8 [29.7, 33.7] | 146.5 [138.0, 151.0] | 14566 [13749, 15031] | 573.4 [560.4, 584.2] | 11.42 [10.99, 12.08] |
| mbs_3k | greedy+lkh | 31.8 [29.7, 33.7] | 140.5 [136.2, 146.0] | 14181 [13596, 14865] | 546.6 [538.3, 554.4] | 11.47 [11.04, 12.11] |
| mbs_3k | ilp+2opt | 21.5 [20.6, 22.6] | 136.0 [128.0, 140.0] | 13576 [12774, 14139] | 554.0 [548.1, 561.3] | 10.93 [10.34, 11.47] |
| mbs_3k | ilp+lkh | 21.5 [20.6, 22.6] | 132.5 [127.0, 139.8] | 13482 [12914, 13966] | 530.8 [525.1, 537.8] | 10.97 [10.38, 11.51] |

All reported medians use 30 shared seeds per mesh and pipeline; none were
excluded for solver failure or missed target. The complete row-level list is
`report/data/pipeline/runs.csv`, and excluded rows with reasons are in
`report/data/pipeline/exclusions.csv`. `report/data/pipeline/summary.csv` uses the
intersection of target-meeting seeds across all pipelines for each mesh.

### Fixed-grid scaling diagnostic

`python -m experiments.scaling --out results/scaling --k 3 --seed 0` uses an
8 m cube in a 20 m domain, cell widths 2, 1, 0.5, 0.4 and 0.25 m, and three
timing repeats per width. The grid grew from 936 to 479,232 free cells.
On these fixed endpoints the fitted log-log slopes for expanded nodes were
0.94 for Dijkstra and 0.64 for A*. The timing slopes were 0.99 and 0.46.
These single-layout diagnostics describe the search footprint on that layout.
They neither estimate a distribution across scenes nor change the worst-case
O(N log N) bound. See `routing_nodes.png` and `routing_time.png` in the output folder.
