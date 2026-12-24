# Numbers for the report

This folder holds the tables of one full run, made on 24/12/2026 on an Apple M5 Pro (18 cores, 48 GB RAM) with
Python 3.14.7, NumPy 2.5.5, and SciPy 1.18.1. `python -m experiments.collect` copies them from `results/`. Do not edit
them by hand.

The run used commit `4eb3c13` plus the changes that added this folder, so `env.json` records `4eb3c13` with local
changes. Figures of the joint methods are in [../figures/tv5/](../figures/tv5/). Other figures stay in `results/`.

## Where to find each number

| Question | File | Columns or rows |
|---|---|---|
| Coverage, viewpoints, tour length of the four pipelines | `pipeline/summary.csv` | `median`, `q1`, `q3` per `mesh`, `pipeline`, `metric` |
| Turns, overlap, flight time | `pipeline/summary.csv` | metrics `n_turns`, `turn_angle_deg`, `overlap`, `flight_time_s` |
| "A is shorter than B" | `pipeline/tests.csv` | `p_holm`, `significant` |
| Time per stage and counters | `pipeline/runs.csv` | `time_*`, `cnt_*` |
| Comparison with FC-Planner | `fcplanner_mbs/summary.csv` | paper values are in the root README |
| Candidate density choice | `tv1/density_summary.csv`, `tv1/density_choice.json` | |
| Sampling-mode ablation | `tv1/ablation_summary.csv`, `tv1/ablation_tests.csv` | |
| Visibility scaling and profile | `tv1/scaling_faces.csv`, `tv1/scaling_views.csv`, `tv1/scaling_fits.json`, `tv1/profiling.json` | |
| Mesh simplification | `tv1/simplification.csv` | |
| Greedy against ILP and LP on real meshes | `tv2/pipeline_summary.csv`, `tv2/real_summary.csv` | `gap_pct`, `lp_bound` |
| Pruning | `tv2/prune_summary.csv` | |
| Set cover ablation and scaling (L and U blocks, not the benchmark meshes) | `tv2/ablation.csv`, `tv2/scaling.csv`, `tv2/tables_tv2.md` | |
| TSP gaps and optimum hits | `tv3/summary_gap_random.csv`, `tv3/summary_gap_tsplib.csv`, `tv3/stats_opt_hits.csv` | |
| TSP scaling | `tv3/summary_scaling.csv` | |
| Tour solvers on routed distances | `tv3/routing_summary_gap.csv`, `tv3/setcover_summary.csv` | |
| Dijkstra against A*, voxel resolution | `routing_study/ablation.csv`, `routing_study/resolution.csv` | |
| Routing profile and scaling | `routing_study/profile.csv`, `scaling/routing_scaling.csv` | |
| Joint methods, 150 candidates | `tv5_real/summary.md`, `tv5_real/tests.csv` | |
| Joint methods, density 0.2 | `tv5_density/summary.md`, `tv5_density/tests.csv` | |
| Joint methods on the box scene, corner example | `tv5/summary.md`, `tv5/tests.csv` | |

## Not in this folder

- **Bircher on BigBen.** `make repro-bircher` takes several hours and was not part of this run. The numbers in
  [report/02](../02-tsp-bircher-notes.md) come from the run of TV3 on 21 and 22/12/2026.
- **Peak memory per pipeline.** `measure_memory` is `false` in `configs/pipeline.yaml`. Each `env.json` of the pipeline
  records the peak resident memory of the whole process.

## Before you quote a time

The times of `pipeline/` and `fcplanner_mbs/` come from one process on an otherwise idle machine. Other studies ran at
the same time as each other, so treat their times as estimates.
