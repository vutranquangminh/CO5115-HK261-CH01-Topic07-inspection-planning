# experiments

Runs pipelines over meshes and seeds, and turns the runs into tables, tests and plots.

```bash
python -m experiments --config configs/<name>.yaml           # the real modules
python -m experiments --config configs/<name>.yaml --workers 6  # same rows, measured times include contention
python -m experiments.collect                                # copy the tables of results/ into report/data/
python -m experiments --config configs/runner_smoke.yaml --stages tests.stub_stages:STAGES
python -m experiments.scaling --out results/scaling          # log-log benchmark of the grid searches
python -m experiments.routing_study --out results/routing_study   # scaling in k, 30-seed ablation, resolution, profile
```

The runner calls the frozen signatures of `PLAN.md` and imports `geometry`, `setcover`, `routing` and `tsp`, unless
`--stages module:ATTR` names another stage table. `tests/stub_stages.py` is such a table: stand-ins that only exist
to exercise the runner. A run on them is not a result.

## Config

A YAML file; `configs/runner_smoke.yaml` is a complete example.

| Key | Meaning |
|---|---|
| `out` | Folder for the output tables (default `results/run`) |
| `seeds` | A number n (seeds 0 .. n-1) or a list of seeds; the seed is passed to `generate_candidates` |
| `tau` | Coverage target passed to `set_cover` |
| `alpha` | Significance level after Holm correction (default 0.05) |
| `measure_memory` | `true` to record peak memory with tracemalloc (default `false`) |
| `candidates` | `n` and `mode`, passed to `generate_candidates`; with `density` (candidates per m2 of surface) the count is `max(n, ceil(density * area))` |
| `camera` | Passed unchanged to `visibility_matrix` as `cam` |
| `voxels` | `res` and `inflate`, passed to `build_voxels` |
| `distance` | Optional keywords for `distance_matrix`, for example `method` and `smooth` |
| `flight` | `speed_mps`, `yaw_rate_rps`, `turn_deg`; with it, each row also gets turns and flight time |
| `meshes` | List of `name`, `path`, `target_faces`; `path` and `target_faces` go to `load_mesh` |
| `pipelines` | List of `name`, `setcover` (method of `set_cover`), `tsp` (method of `solve_tour`) |

## Output

In the `out` folder of the config:

| File | Content |
|---|---|
| `runs.csv` | One row per mesh, seed and pipeline: coverage, overlap, viewpoints, tour length, turns, flight time, time per phase, peak memory, counters |
| `summary.csv` | Median, quartiles, IQR, mean and 95% CI per mesh, pipeline and metric |
| `tests.csv` | Pairwise Wilcoxon signed-rank tests between pipelines, paired by seed, Holm-corrected |
| `env.json` | Hardware, library versions and the config |

Notes:

- On one mesh and seed, pipelines that share a set cover share its distance matrix; the recorded time is that of the
  first computation.
- A stage that declares a `counters` keyword gets a dict to fill; its content lands in `runs.csv` as
  `cnt_<phase>_<name>`.
- `measure_memory: true` records peak memory with tracemalloc. It slows Python code, so take timings from a run with
  it off.
- With 5 paired runs the smallest two-sided Wilcoxon p-value is 0.0625; significance needs more seeds.

## Coverage path metrics

`experiments/flight.py` measures the metrics that the assignment lists for coverage path planning.

- `overlap` is the area share of the seen surface that two or more selected viewpoints see.
- `flown_length` is the length of the path that `routing.leg_polylines` rebuilds. It equals `tour_length`.
- `n_turns` counts path vertices where the heading changes by more than `turn_deg`. `turn_angle_deg` sums every change.
- `flight_time_s` adds, per leg, the slower of flying at `speed_mps` and yawing at `yaw_rate_rps`. It ignores
  acceleration and hover, so it is a lower bound.

None of these is counted in a `time_*` column.

## Integrated study

Run `make pipeline` after the [LKH setup](../README.md). The runner first removes
blocked candidates, then builds Vis and uses the area visible from the remaining
candidates as the denominator of `tau`. See the [data contract](../docs/03-pipeline-and-data.md).
The grid in this configuration uses 2 m cells for tractable all-pairs searches.
With a 0.4 m UAV radius, the effective obstacle margin is
`0.4 + sqrt(3) * 2.0 / 2 = 2.13 m`. Finer resolutions are a separate sensitivity study;
run `python -m experiments.voxel_ablation hoa_hakanaia --seeds 5` to compare candidate
rejections and coverage on one mesh.

`python -m experiments.voxel_diagnostic data/meshes/BigBen.stl --res 2.0` compares the
six-ray interior vote with generalized winding number on voxel-centre points. It reports
the share of reference-free, non-surface centres classified as solid by the vote.

- `budget_seconds` is a per-stage acceptance cap. ILP and LKH receive native solver
  time limits; greedy and 2-opt are checked after returning, so the runner cannot
  interrupt a hung Python solver. Report their measured wall times as well as the cap.
- `setcover_options` and `tsp_options` are per pipeline. LKH receives seed + 1
  because zero requests an unseeded run. The same seed is used across cover methods.
  Greedy and NN + 2-opt are deterministic.
- A failed solver leaves an error row. Nonoptimal ILP, failed and below-target runs
  are excluded from comparisons. The CLI exits unsuccessfully after writing tables
  if any rows are invalid. Check run counts before quoting results.
- Tests join by mesh and seed. `n_pairs` counts shared seeds and `n` excludes zero
  differences. For up to 100 nonzero differences, the two-sided signed-rank test
  uses exact sign enumeration by subset-sum counts on doubled midranks.
  Larger samples use the asymptotic approximation. Holm families are per mesh and metric.
- `cache_dir` is a root for a fingerprinted run directory derived from meshes,
  candidates, camera and voxel settings. It enables Vis export and per-pipeline
  distance files with selected column indices without replacing TV1's shared cache.
  Files within the same run directory are overwritten on rerun.
- `summary.csv` includes each pipeline on the intersection of successful,
  target-meeting seeds for every pipeline on that mesh. `exclusions.csv` lists
  failed and below-target rows with their seed and reason; a header-only file
  means no rows were excluded.
- `peak_mem_mb` measures traced Python allocations only. Zero means tracing was off.
  On Unix, `env.json` also records process-wide maximum RSS in bytes for the runner
  (including native libraries) and child processes separately. These high-water
  marks cannot be summed or attributed to an individual phase.
