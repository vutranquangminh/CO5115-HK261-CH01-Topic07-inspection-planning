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
| `ilp` | Exact partial cover ILP (x_v, y_f), HiGHS through `scipy.optimize.milp` | Optimal when `counters["ilp_status"] == "optimal"` |
| `lp` | LP relaxation, rounded in decreasing x_v and pruned | None; `counters["lp_bound"]` is a lower bound on OPT |

`prune=True` drops redundant viewpoints afterwards (reverse delete); it never makes the cover larger.

## Conventions

- `tau` is the fraction of the *coverable* area: faces that no candidate sees cannot be covered by any choice, and
  `counters["coverable_fraction"]` reports the observable share of the total area (a property of the candidates of `geometry/`).
- Areas are quantised to 64-bit integers inside the greedy variants, so the three of them break ties identically.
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
The run replaces results/tv2/real.csv and real_summary.csv. The summary uses median [Q1, Q3],
counts feasible and achieved global targets, and applies Holm across all mesh/threshold pairs.
It stops before summarizing incomplete ILP certificates. Raw times are diagnostics only.
See report/03-setcover-notes.md for the assumptions and observed gaps.

- coverage_global = covered area / total area. coverable_fraction = observable area / total area.
- covered_fraction_of_coverable = covered area / observable area. This is the solver's target.
- global_target_feasible checks whether all candidates together can reach tau globally.
  global_target_met checks the returned selection. Neither flag changes the optimization target.
- Empty visibility raises ValueError. The public ilp method rejects uncertified solutions.
  Call solve_ilp directly to inspect an incumbent, status and dual bound after timeout.
  An unavailable bound is NaN. A zero lower bound remains zero.
- The public greedy methods maximize newly covered area. For the count-based harmonic
  theorem use greedy_lazy(inst, 1.0, weights="count").
