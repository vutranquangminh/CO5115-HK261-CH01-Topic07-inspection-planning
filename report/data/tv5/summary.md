# TV5 study summary

Config `configs/tv5_study.json`, report seeds 0..29, tuning seeds 100..109, nominal n_cands 300 (median |V| = 300), tau 0.95, commit 4eb3c13, date 2026-12-24.

All results use a synthetic convex box; they show how the methods behave, they are not the final numbers. The ACO variants compared in E1 share one budget (n_ants x n_iter evaluations); the greedy methods are single deterministic passes, so ACO uses far more time than they do (see the time table in E3). Groups: greedy2p and dagreedy are one-pass constructions (equal cost); aco and aco_nophero share an equal evaluation budget (n_ants x n_iter, same seeds). Any claim across the two groups must mention the time difference. Differences `a - b` below are paired by instance; negative means `a` is better (shorter).

## E1 Ablation (tuning seeds only)

Ranges tried: lam in [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0], beta in [1.0, 2.0, 4.0] (local_search on), then local_search off at the best beta; 10 tuning instances, ACO budget 20 x 50, seed = instance seed.

| lam | length median [q1, q3] (m) | viewpoints median [q1, q3] |
|---|---|---|
| 0.0 | 82.821 [81.974, 83.888] | 7.0 [7.0, 7.8] |
| 0.25 | 78.943 [78.225, 79.876] | 7.0 [7.0, 8.0] |
| 0.5 | 78.452 [76.138, 79.674] | 7.5 [7.0, 8.0] |
| 1.0 | 78.197 [74.071, 79.791] | 8.0 [7.2, 8.8] |
| 2.0 | 77.549 [75.466, 78.317] | 8.0 [7.2, 8.0] |
| 4.0 | 77.937 [76.410, 78.372] | 8.0 [8.0, 9.0] |
| 8.0 | 76.933 [75.414, 78.387] | 9.0 [8.0, 10.0] |
| 16.0 | 76.615 [76.088, 78.533] | 9.5 [9.0, 11.0] |
| 32.0 | 78.814 [76.329, 79.727] | 10.0 [10.0, 12.5] |
| 64.0 | 79.972 [78.321, 81.516] | 12.0 [11.0, 13.8] |

| beta | local_search | ACO length median [q1, q3] (m) |
|---|---|---|
| 1.0 | True | 77.178 [76.068, 77.538] |
| 2.0 | True | 75.639 [75.021, 75.987] |
| 4.0 | True | 75.572 [74.927, 76.130] |
| 4.0 | False | 81.544 [80.589, 82.549] |

alpha ablation at beta = 4.0, local_search = True (same budget; alpha = 0 ignores the pheromone, a randomised multi-start of the same construction + local search). alpha is kept at 1.0 in the chosen ACO; alpha = 0 is the `aco_nophero` baseline.

| alpha | ACO length median [q1, q3] (m) |
|---|---|
| 0.0 | 74.954 [73.977, 76.359] |
| 1.0 | 75.572 [74.927, 76.130] |

**Chosen: lam = 16.0, beta = 4.0, local_search = True** (smallest median length on the tuning seeds; written to `chosen.json`).

## E2 Optimality gap on small instances (exact)

30 instances, box [3.0, 2.0, 2.0], 14 candidates, tau = 0.9 x coverable; 0 skipped (joint optimum length 0). gap% = 100 (L - L_joint) / L_joint. `exact two-phase` is the best two-phase answer (minimum set cover, then optimal tour), i.e. the decomposition error is a lower bound for any two-phase method.

| method | median gap % | IQR % | max gap % | at optimum |
|---|---|---|---|---|
| exact two-phase | 0.00 | 0.97 | 17.16 | 22/30 |
| greedy2p | 22.79 | 17.39 | 61.77 | 0/30 |
| dagreedy | 11.20 | 12.10 | 24.03 | 2/30 |
| aco | 0.00 | 0.00 | 4.53 | 27/30 |
| aco_nophero | 0.00 | 0.00 | 3.96 | 28/30 |

Median viewpoints: joint optimum 5, exact two-phase optimum 5.

Wilcoxon signed-rank (two-sided), Holm-corrected within each family:

| family | a | b | n | median(a-b) | W | p | p Holm | significant at 0.05 |
|---|---|---|---|---|---|---|---|---|
| E2 gap | dagreedy | greedy2p | 30 | -12.8391 | 2.0 | 7.033e-06 | 1.682e-05 | yes |
| E2 gap | aco | greedy2p | 30 | -22.7901 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E2 gap | aco_nophero | greedy2p | 30 | -22.7901 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E2 gap | aco | dagreedy | 30 | -11.2041 | 0.0 | 5.606e-06 | 1.682e-05 | yes |
| E2 gap | aco_nophero | dagreedy | 30 | -11.2041 | 0.0 | 3.79e-06 | 1.516e-05 | yes |
| E2 gap | aco | aco_nophero | 30 | 0.0000 | 5.0 | 0.5002 | 0.5002 | no |

## E3 Main comparison (report instances)

length (m)

| method | median [q1, q3] | IQR | mean | 95% CI |
|---|---|---|---|---|
| greedy2p | 83.529 [81.565, 85.590] | 4.025 | 84.414 | +-1.336 |
| dagreedy | 78.845 [77.418, 80.736] | 3.318 | 79.039 | +-0.974 |
| aco | 75.220 [74.070, 75.928] | 1.857 | 75.088 | +-0.491 |
| aco_nophero | 75.305 [74.524, 76.273] | 1.749 | 75.322 | +-0.419 |

viewpoints

| method | median [q1, q3] | IQR | mean | 95% CI |
|---|---|---|---|---|
| greedy2p | 7.0 [7.0, 8.0] | 1.0 | 7.5 | +-0.2 |
| dagreedy | 10.0 [9.0, 10.0] | 1.0 | 9.7 | +-0.4 |
| aco | 8.5 [8.0, 9.0] | 1.0 | 8.5 | +-0.2 |
| aco_nophero | 9.0 [8.0, 9.0] | 1.0 | 8.8 | +-0.4 |

time (s)

| method | median [q1, q3] | IQR | mean | 95% CI |
|---|---|---|---|---|
| greedy2p | 0.0007 [0.0007, 0.0008] | 0.0001 | 0.0007 | +-0.0000 |
| dagreedy | 0.0007 [0.0006, 0.0007] | 0.0001 | 0.0007 | +-0.0000 |
| aco | 0.6877 [0.6637, 0.7057] | 0.0419 | 0.6890 | +-0.0122 |
| aco_nophero | 0.6931 [0.6680, 0.7099] | 0.0419 | 0.6912 | +-0.0111 |

Wilcoxon signed-rank (two-sided), Holm-corrected within each family:

| family | a | b | n | median(a-b) | W | p | p Holm | significant at 0.05 |
|---|---|---|---|---|---|---|---|---|
| E3 length | dagreedy | greedy2p | 30 | -5.3952 | 21.0 | 8.326e-07 | 1.665e-06 | yes |
| E3 length | aco | greedy2p | 30 | -8.8847 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E3 length | aco_nophero | greedy2p | 30 | -8.7019 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E3 length | aco | dagreedy | 30 | -3.8603 | 3.0 | 9.313e-09 | 2.794e-08 | yes |
| E3 length | aco_nophero | dagreedy | 30 | -3.6824 | 1.0 | 3.725e-09 | 1.49e-08 | yes |
| E3 length | aco | aco_nophero | 30 | 0.0000 | 170.0 | 0.4524 | 0.4524 | no |
| E3 viewpoints | dagreedy | greedy2p | 30 | 2.0000 | 0.0 | 1.39e-06 | 8.343e-06 | yes |
| E3 viewpoints | aco | greedy2p | 30 | 1.0000 | 8.0 | 2.603e-05 | 0.0001302 | yes |
| E3 viewpoints | aco_nophero | greedy2p | 30 | 1.0000 | 0.0 | 3.034e-05 | 0.0001302 | yes |
| E3 viewpoints | aco | dagreedy | 30 | -1.0000 | 9.0 | 9.871e-05 | 0.0002961 | yes |
| E3 viewpoints | aco_nophero | dagreedy | 30 | -1.0000 | 44.0 | 0.003533 | 0.007066 | yes |
| E3 viewpoints | aco | aco_nophero | 30 | 0.0000 | 49.0 | 0.1693 | 0.1693 | no |

## E4 ACO robustness

ACO with seeds 0..29 on each instance; dagreedy and greedy2p are deterministic, so the test is a one-sample Wilcoxon of (aco - deterministic) against 0.

| instance | ACO median [q1, q3] | min | max | dagreedy | greedy2p |
|---|---|---|---|---|---|
| 0 | 75.368 [74.980, 75.737] | 73.646 | 77.164 | 79.265 | 81.485 |
| 1 | 75.669 [75.390, 76.056] | 74.009 | 76.454 | 80.135 | 85.415 |
| 2 | 76.841 [76.031, 77.586] | 73.023 | 78.007 | 77.242 | 86.544 |

Wilcoxon signed-rank (two-sided), Holm-corrected within each family:

| family | a | b | n | median(a-b) | W | p | p Holm | significant at 0.05 |
|---|---|---|---|---|---|---|---|---|
| E4 robustness | aco(inst 0) | dagreedy | 30 | -3.8966 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E4 robustness | aco(inst 0) | greedy2p | 30 | -6.1172 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E4 robustness | aco(inst 1) | dagreedy | 30 | -4.4659 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E4 robustness | aco(inst 1) | greedy2p | 30 | -9.7462 | 0.0 | 1.863e-09 | 1.118e-08 | yes |
| E4 robustness | aco(inst 2) | dagreedy | 30 | -0.4013 | 113.0 | 0.01283 | 0.01283 | yes |
| E4 robustness | aco(inst 2) | greedy2p | 30 | -9.7034 | 0.0 | 1.863e-09 | 1.118e-08 | yes |

## E5 Scaling

Scene seed 0; dagreedy (lam = 16.0) and ACO (5 ants x 2 iterations, reported per ant); times are the median of 3 runs, scene construction excluded. Peak memory from a separate tracemalloc run of the algorithm only (scene, Vis and D are built before tracing, so excluded). A fitted time slope below the theoretical one means fixed Python overhead still dominates at these sizes.

| \|V\| | \|F\| | nnz | \|S\| | dagreedy (s) | ACO per ant (s) | insertion_evals | gain_updates | ACO steps | dagreedy MB | ACO MB |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 376 | 3242 | 9 | 0.0007 | 0.00066 | 3600 | 3198 | 100 | 0.1 | 0.1 |
| 200 | 376 | 6197 | 8 | 0.0007 | 0.00072 | 5600 | 6098 | 101 | 0.1 | 0.4 |
| 400 | 376 | 12360 | 8 | 0.0007 | 0.00088 | 11200 | 12064 | 105 | 0.2 | 1.4 |
| 800 | 376 | 24719 | 10 | 0.0011 | 0.00106 | 36000 | 24506 | 107 | 0.4 | 5.4 |
| 1600 | 376 | 48843 | 8 | 0.0013 | 0.00130 | 44800 | 47595 | 109 | 0.7 | 21.0 |
| 3200 | 376 | 99377 | 10 | 0.0034 | 0.00277 | 144000 | 97870 | 102 | 1.5 | 83.0 |

Log-log slopes against |V| (np.polyfit on logs):

| quantity | fitted slope | theory |
|---|---|---|
| dagreedy time | 0.44 | about 1 if \|S\| stays roughly constant: O(nnz + \|V\|\|S\|^2) |
| ACO time per ant | 0.38 | 1 for construction O(nnz touched + \|S\|\|V\|); pheromone update O(\|V\|^2) per iteration pushes it toward 2 |
| dagreedy insertion_evals (counter) | 1.07 | \|V\| \|S\|^2 with \|S\| roughly constant: about 1 |
| dagreedy gain_updates (counter) | 0.99 | O(nnz): about 1 |
| ACO steps per ant (counter) | 0.01 | about 0 (steps = \|S\| per ant, each step costs O(\|V\|)) |
| nnz(Vis) | 0.99 | about 1 (each candidate sees a bounded patch) |
| \|S\| (greedy plan size) | 0.03 | about 0 if the plan size saturates |
| dagreedy peak memory (beyond D and Vis) | 0.98 | about 1: O(\|V\| + \|F\|) extra |
| ACO peak memory (beyond D and Vis) | 1.88 | about 2: the pheromone matrix is \|V\|^2 |

Exact DP (box [3.0, 2.0, 2.0], median of 3 runs); theory ratio between rows = 2^(n_k - n_{k-1}) (n_k / n_{k-1})^2 = 4 ((n+2)/n)^2 for n -> n+2, from O(2^n n^2).

Measured mean time ratio 3.88 against mean transitions ratio 5.95, consistent with per-mask overhead dominating (2^n masks, vectorised n^2 inner work).

| n | time (s) | dp_states | transitions | time ratio | theory ratio | transitions ratio |
|---|---|---|---|---|---|---|
| 8 | 0.0030 | 777 | 2815 |  |  |  |
| 10 | 0.0108 | 4107 | 18943 | 3.66 | 6.25 | 6.73 |
| 12 | 0.0432 | 20493 | 114687 | 3.99 | 5.76 | 6.05 |
| 14 | 0.1709 | 98319 | 647167 | 3.96 | 5.44 | 5.64 |
| 16 | 0.6688 | 458769 | 3473407 | 3.91 | 5.22 | 5.37 |

## Profile

Top 3 functions by cumulative time (full top 12 in `profile.txt`):

- dagreedy: <lambda> (study.py:413) 0.002s; distance_aware_greedy (greedy.py:16) 0.002s; take (greedy.py:60) 0.001s
- aco: <lambda> (study.py:414) 0.017s; aco_joint (aco.py:18) 0.017s; construct (aco.py:71) 0.013s

## Environment

```
{
 "python": "3.14.7",
 "numpy": "2.5.5",
 "scipy": "1.18.1",
 "matplotlib": "3.11.2",
 "platform": "macOS-27.3-arm64-arm-64bit-Mach-O",
 "processor": "arm",
 "cpu_count": 18,
 "git_commit": "4eb3c13",
 "date": "2026-12-24"
}
```
