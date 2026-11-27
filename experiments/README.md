# experiments

Runs pipelines over meshes and seeds, and turns the runs into tables, tests and plots.

```bash
python -m experiments --config configs/<name>.yaml           # the real modules
python -m experiments --config configs/runner_smoke.yaml --stages tests.stub_stages:STAGES
python -m experiments.scaling --out results/scaling          # log-log benchmark of the grid searches
```

The runner calls the frozen signatures of `PLAN.md` and imports `geometry`, `setcover`, `routing` and `tsp`, unless
`--stages module:ATTR` names another stage table. `tests/stub_stages.py` is such a table: stand-ins that only exist
to exercise the runner. A run on them is not a result.

Output, in the `out` folder of the config:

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
