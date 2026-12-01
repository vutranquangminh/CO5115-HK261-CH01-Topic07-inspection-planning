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
  `counters["coverable_fraction"]` reports their share of the total area (a property of the candidates of `geometry/`).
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
