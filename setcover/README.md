# setcover

Phase 1 (TV2): choose the viewpoints with (partial) set cover on the visibility matrix of `geometry/`.

```python
from setcover import set_cover

counters = {}
S = set_cover(Vis, areas, tau=0.95, method="lazy", counters=counters)  # Vis: (|F|, |V|) 0/1
```

## Methods

| `method` | What it does | Guarantee |
|---|---|---|
| `greedy` | Recomputes every gain each iteration | k <= H(Delta) * OPT for tau = 100%, counting faces |
| `lazy` | Max-heap of stale gains (Minoux 1978); same result as `greedy` | Same as `greedy` |
| `incremental` | Subtracts a face's area from every viewpoint that sees it; same result as `greedy` | Same as `greedy` |
| `ilp` | Exact partial cover ILP (x_v, y_f), HiGHS through `scipy.optimize.milp` | Certified optimum or raises `ILPNotCertified` |
| `lp` | LP relaxation, rounded in decreasing x_v and pruned | None; `counters["lp_bound"]` is a lower bound on OPT |

`prune=True` drops redundant viewpoints afterwards (reverse delete); it never makes the cover larger.

## Conventions

- `tau` is the fraction of the *coverable* area: faces that no candidate sees cannot be covered by any choice, and
  `counters["coverable_fraction"]` reports the observable share of the total area (a property of the candidates of `geometry/`).
- Areas are quantised to 64-bit integers for greedy gain ordering, so the variants break ties identically.
  Partial area stopping, LP rounding and pruning use the original areas.
- Counters: `heap_pops`, `gain_evals`, `gain_updates`, `entries_touched`, `iterations`, `k`, `pruned`, `ilp_bound`,
  `lp_bound`, depending on the method.
- A bad `tau`, an unknown method or a `Vis` / `areas` size mismatch raises `ValueError`.

## Study

```bash
python -m setcover.study all --config configs/setcover_study.json   # raw CSVs in results/tv2/
python -m setcover.study_report --out results/tv2                    # tables and figures
```

The L and U blocks and their visibility come from `setcover/standin_geometry.py`, a stand-in for `geometry/`
(centroid-only visibility, brute-force occlusion). Those runs check the solvers; they become results once rerun on
the `Vis` matrices of `geometry/`. `study_report` needs pandas, matplotlib and tabulate, which are not in
`requirements.txt` yet.

## Real mesh validation

Run `python -m setcover.real_study` from the repository root with requirements.txt installed.
The settings in configs/setcover_real.json generate one shared Vis per mesh and seed.
This is a standalone solver benchmark, not the end-to-end pipeline configuration.
For the integrated comparison after the agreed pipeline config is available, run
`python -m setcover.real_study --pipeline-config configs/pipeline.yaml`. It calls the
pipeline's prepare_instance for each configured mesh/seed and uses its tau and
budget_seconds. It writes separate pipeline.csv, pipeline_summary.csv and
pipeline_manifest.json outputs so neither study overwrites the other.
The run replaces results/tv2/real.csv and real_summary.csv. If interrupted it leaves
a partial raw CSV, removes any stale summary, and the next run overwrites the raw file. The summary uses median [Q1, Q3],
counts feasible and achieved global targets, and records ILP and LP certification separately.
Exact gaps use certified ILP pairs only; LP bounds use certified LP runs only. The summary
is written even if the paired study is incomplete, then the command exits with an error.
It reports ties and nonzero gaps instead of a significance test against OPT, since OPT is
a lower bound by construction. Raw times are diagnostics only: greedy is unbounded,
ILP and LP each have their own time_limit. real_manifest.json records config and geometry
source hashes for reproducibility.
See report/03-setcover-notes.md for the assumptions and observed gaps.

`python -m setcover.prune_study` runs on the same pipeline instances at tau 0.95 and 1. It measures prune
against the ILP optimum, area against count weights, and how much of the skipped surface lies in the lowest
10% of the mesh height. It writes results/tv2/prune.csv and prune_summary.csv.

- coverage_global = covered area / total area. coverable_fraction = observable area / total area.
- covered_fraction_of_coverable = covered area / observable area. This is the solver's target.
- global_target_feasible checks whether all candidates together can reach tau globally.
  global_target_met checks the returned selection. Neither flag changes the optimization target.
- Empty visibility raises ValueError. The public ilp method raises ILPNotCertified (a RuntimeError) on an uncertified solve.
  The supplied counters retain ilp_status and ilp_bound. The exception's result field,
  or a direct call to solve_ilp, exposes the incumbent, status and dual bound after timeout.
  An unavailable bound is NaN. A zero lower bound remains zero.
- The public greedy methods maximize newly covered area. For the count-based harmonic
  theorem use greedy_lazy(inst, 1.0, weights="count").
