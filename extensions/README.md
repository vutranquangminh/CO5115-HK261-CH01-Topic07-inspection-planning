# extensions/ (TV5)

The joint problem: choose the viewpoints and the tour together, instead of set cover first and TSP second. Also the
exact reference, a hand-built counterexample and the evaluation study.

## Public functions

- `tour_length(D, order)`: closed tour length, O(k).
- `coverage(Vis, areas, order)`: covered area fraction, O(nnz(Vis)) per call (tocsc converts the whole matrix).
- `two_opt(D, order, counters=None)`: 2-opt local search, O(k^2) evaluations per pass.
- `distance_aware_greedy(Vis, areas, tau, D, lam)`: greedy set cover with cost `1 + lam * insertion / dbar`;
  O(nnz + |V| |S|^2) time (lazy heap is not valid, insertion costs can fall). `lam = 0` is the classic two-phase greedy.
- `aco_joint(Vis, areas, tau, D, ...)`: MAX-MIN Ant System building set and tour at once; O(|V|^2) memory (pheromone).
- `exact_small(Vis, areas, tau, D)`: exact joint optimum and best two-phase answer by subset DP, O(2^n n^2), n <= 16.
- `corner_instance()`: hand-built instance where the optimal two-phase tour is much longer than the joint optimum.
- `box_scene(n_cands, seed, ...)`: synthetic convex box scene (mesh, candidates, Vis, D, flight legs).
- `study.py`: the evaluation study (below).

## Commands

```bash
make run                                                   # test, study, viz: the full TV5 evaluation
make quick                                                 # smoke test of the study, seconds, writes results/tv5_quick
python -m extensions.study --config configs/tv5_study.json [--quick]
```

## Outputs

`python -m extensions.study` writes to `results/tv5/` (ignored by git): `summary.md` (all tables, chosen parameters,
parameter ranges, slopes), CSVs per experiment, `tests.csv` (every statistical test with Holm correction),
`chosen.json` (lam and ACO parameters picked on tuning seeds only, read by `python -m viz --config`), `env.json`,
`profile.txt` and five figures, copied to `report/figures/tv5/`. Experiments: E1 ablation, E2 optimality gap on small
instances, E3 main comparison, E4 ACO robustness (30 seeds per instance), E5 scaling and exact DP scaling.

## Stand-in note

Every result of this module is on the synthetic convex box, a stand-in until `geometry/` and `routing/` are merged.
Then build `Vis` with `visibility_matrix` and `D` over all candidates with `distance_matrix(cands[:, :3], voxels)`, and
rerun the study on the real meshes before quoting numbers.
