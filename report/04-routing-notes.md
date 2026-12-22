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
The experiment uses the four original repository STL files, 150 normal-offset
candidates per seed, a 90° × 60° camera, 1–12 m range and a 60° incidence limit.
The 2 m grid trades resolution for tractable searches. We use the 0.4 m UAV radius,
A* and smoothing. The fixed configuration is in `configs/pipeline.yaml`.

Each candidate seed 0–29 defines a different instance. Greedy and ILP share
the filtered candidate pool. NN + 2-opt and LKH share the same distance matrix
for a given selection. LKH uses seed + 1, one run and at most 100 trials.
NN + 2-opt has a 10,000-round cap. Each cover or tour solver has a 10 s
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

The clean run at commit `024a88db54a9d65e48f065b6da89657cc9efb1a7` used an Apple M3 Pro with 36 GiB RAM and
Python 3.15.2. It completed all 480 combinations. Each cell below is the median
[Q1, Q3] over the same 30 seeds for every pipeline on that mesh. No selected
camera required snapping. All 480 rows met the target; `exclusions.csv` contains only its header.
Each of the 48 comparisons had 30 shared seeds before removing ties.

| Mesh | Pipeline | Total coverage (%) | Coverage of coverable area (%) | Cameras | Closed length (m) |
|---|---|---:|---:|---:|---:|
| hoa_hakanaia | greedy+2opt | 93.81 [92.50, 94.55] | 95.70 [95.45, 96.03] | 15.00 [14.00, 15.75] | 118.61 [115.42, 121.70] |
| hoa_hakanaia | greedy+lkh | 93.81 [92.50, 94.55] | 95.70 [95.45, 96.03] | 15.00 [14.00, 15.75] | 115.76 [113.03, 119.95] |
| hoa_hakanaia | ilp+2opt | 93.36 [92.39, 94.46] | 95.46 [95.11, 95.74] | 14.00 [13.00, 14.00] | 117.15 [113.26, 124.60] |
| hoa_hakanaia | ilp+lkh | 93.36 [92.39, 94.46] | 95.46 [95.11, 95.74] | 14.00 [13.00, 14.00] | 113.83 [110.05, 117.17] |
| BigBen | greedy+2opt | 56.08 [54.75, 57.53] | 95.21 [95.12, 95.39] | 57.00 [55.00, 58.75] | 525.53 [511.58, 551.00] |
| BigBen | greedy+lkh | 56.08 [54.75, 57.53] | 95.21 [95.12, 95.39] | 57.00 [55.00, 58.75] | 503.09 [491.62, 528.68] |
| BigBen | ilp+2opt | 56.06 [54.70, 57.53] | 95.13 [95.08, 95.19] | 56.00 [55.00, 57.00] | 527.94 [512.31, 548.87] |
| BigBen | ilp+lkh | 56.06 [54.70, 57.53] | 95.13 [95.08, 95.19] | 56.00 [55.00, 57.00] | 503.99 [489.53, 527.88] |
| solarPlant | greedy+2opt | 60.26 [57.38, 64.12] | 95.55 [95.24, 95.82] | 27.00 [25.00, 28.75] | 312.99 [281.00, 333.96] |
| solarPlant | greedy+lkh | 60.26 [57.38, 64.12] | 95.55 [95.24, 95.82] | 27.00 [25.00, 28.75] | 301.11 [275.93, 323.92] |
| solarPlant | ilp+2opt | 60.08 [57.37, 64.12] | 95.40 [95.21, 95.72] | 27.00 [25.00, 28.00] | 311.36 [275.67, 330.14] |
| solarPlant | ilp+lkh | 60.08 [57.37, 64.12] | 95.40 [95.21, 95.72] | 27.00 [25.00, 28.00] | 304.53 [273.32, 323.71] |
| mbs_3k | greedy+2opt | 27.23 [25.55, 29.10] | 95.50 [95.30, 95.64] | 43.00 [41.00, 46.00] | 581.17 [548.63, 598.01] |
| mbs_3k | greedy+lkh | 27.23 [25.55, 29.10] | 95.50 [95.30, 95.64] | 43.00 [41.00, 46.00] | 548.65 [522.71, 572.75] |
| mbs_3k | ilp+2opt | 27.21 [25.52, 29.10] | 95.33 [95.24, 95.51] | 43.00 [41.00, 46.00] | 573.79 [548.45, 608.09] |
| mbs_3k | ilp+lkh | 27.21 [25.52, 29.10] | 95.33 [95.24, 95.51] | 43.00 [41.00, 46.00] | 548.90 [527.99, 573.29] |

On mbs_3k, greedy + 2-opt reached a median 95.50% of coverable area but only
27.23% of total area. A tour solver can reorder the selected cameras but cannot
recover unobserved faces. A follow-up study should vary the number of candidates
and cell width independently, using the same seeds. These measurements alone
cannot distinguish geometric occlusion from loss due to sampling or voxelisation.

The runner recorded native process and child RSS separately in `env.json`; Python
tracing was off. No tests ran during the benchmark. The 10 s setting is an
acceptance cap per set-cover and tour stage, not an interruptible shared time
budget: ILP and LKH receive native limits, while greedy and 2-opt are checked
after returning. All measured solver calls stayed well below the cap:

| Solver stage | Calls | Median [Q1, Q3] (ms) | Maximum (ms) |
|---|---:|---:|---:|
| Greedy set cover | 120 | 1.14 [0.78, 1.48] | 1.91 |
| ILP set cover | 120 | 20.02 [11.18, 51.04] | 404.03 |
| NN + 2-opt | 240 | 0.63 [0.39, 0.87] | 1.92 |
| LKH | 240 | 11.36 [10.13, 14.46] | 44.86 |

All reported medians use 30 shared seeds per mesh and pipeline; none were
excluded for solver failure or missed target. The complete row-level list is
`results/pipeline/runs.csv`, and excluded rows with reasons are in
`results/pipeline/exclusions.csv`. `results/pipeline/summary.csv` now uses the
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
