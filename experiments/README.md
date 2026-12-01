# experiments

Runs pipelines over meshes and seeds, and turns the runs into tables, tests and plots.

```bash
python -m experiments --config configs/<name>.yaml           # the real modules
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
| `candidates` | `n` and `mode`, passed to `generate_candidates` |
| `camera` | Passed unchanged to `visibility_matrix` as `cam` |
| `voxels` | `res` and `inflate`, passed to `build_voxels` |
| `distance` | Optional keywords for `distance_matrix`, for example `method` and `smooth` |
| `meshes` | List of `name`, `path`, `target_faces`; `path` and `target_faces` go to `load_mesh` |
| `pipelines` | List of `name`, `setcover` (method of `set_cover`), `tsp` (method of `solve_tour`) |

## Output

In the `out` folder of the config:

| File | Content |
|---|---|
| `runs.csv` | One row per mesh, seed and pipeline: coverage, viewpoints, tour length, time per phase, peak memory, counters |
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
