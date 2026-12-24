# TV5 real-mesh study

Chosen on the tuning mesh: `{"lam": 1.0, "aco": {"n_ants": 20, "n_iter": 50, "alpha": 2.0, "beta": 4.0, "rho": 0.3, "local_search": true}, "lkh": {"runs": 10, "seed": 1}}`

## R2 main comparison, median [q1, q3]

| mesh | method | length (m) | viewpoints | coverage of total (%) | time (s) |
|---|---|---|---|---|---|
| solarPlant | greedy2p | 388.9 [371.9, 407.1] | 39.0 [37.0, 40.8] | 94.6 [93.9, 95.3] | 0.0037 [0.0034, 0.0042] |
| solarPlant | ilp2opt | 371.2 [354.3, 389.0] | 35.5 [35.0, 36.8] | 94.6 [94.2, 95.3] | 0.0950 [0.0713, 0.1770] |
| solarPlant | ilp_lkh | 358.4 [345.4, 371.4] | 35.5 [35.0, 36.8] | 94.6 [94.2, 95.3] | 0.1162 [0.0991, 0.1952] |
| solarPlant | dagreedy | 359.5 [349.7, 369.2] | 39.0 [38.0, 40.8] | 94.6 [93.9, 95.0] | 0.0042 [0.0037, 0.0054] |
| solarPlant | ilp_restart | 358.4 [345.4, 371.4] | 35.5 [35.0, 36.8] | 94.6 [94.2, 95.3] | 1.3956 [1.2967, 1.4682] |
| solarPlant | aco | 316.8 [309.1, 335.6] | 39.0 [38.0, 40.0] | 94.2 [93.9, 95.0] | 3.7284 [3.5755, 3.8739] |
| solarPlant | aco_nophero | 354.4 [345.5, 366.1] | 41.0 [40.0, 42.8] | 94.2 [93.9, 95.0] | 4.6102 [4.3503, 4.7583] |
| BigBen | greedy2p | 706.4 [676.0, 716.1] | 80.0 [77.2, 81.0] | 94.7 [94.6, 94.9] | 0.0133 [0.0128, 0.0140] |
| BigBen | ilp2opt | 653.0 [634.5, 665.1] | 73.0 [72.0, 74.0] | 94.6 [94.4, 94.8] | 0.7697 [0.5705, 0.9358] |
| BigBen | ilp_lkh | 618.9 [606.5, 628.2] | 73.0 [72.0, 74.0] | 94.6 [94.4, 94.8] | 0.8454 [0.6355, 0.9905] |
| BigBen | dagreedy | 655.9 [636.6, 671.7] | 80.5 [79.0, 82.0] | 94.7 [94.5, 94.9] | 0.0147 [0.0140, 0.0153] |
| BigBen | ilp_restart | 633.2 [620.9, 642.3] | 73.0 [72.0, 74.0] | 94.6 [94.4, 94.8] | 3.6518 [3.4084, 3.8415] |
| BigBen | aco | 601.9 [589.8, 620.2] | 80.0 [78.2, 82.0] | 94.6 [94.5, 94.8] | 9.5976 [9.2677, 10.2429] |
| BigBen | aco_nophero | 693.0 [687.0, 697.3] | 90.5 [88.0, 92.8] | 94.6 [94.4, 94.8] | 11.3340 [11.1158, 11.7026] |
| mbs_3k | greedy2p | 1142.0 [1118.7, 1170.7] | 150.0 [148.2, 154.0] | 89.5 [89.3, 89.9] | 0.0661 [0.0640, 0.0705] |
| mbs_3k | ilp2opt | 1080.3 [1066.0, 1096.7] | 139.0 [137.0, 141.8] | 89.6 [89.3, 90.0] | 1.7686 [1.4783, 2.1755] |
| mbs_3k | ilp_lkh | 1039.7 [1020.9, 1047.7] | 139.0 [137.0, 141.8] | 89.6 [89.3, 90.0] | 2.2385 [1.7216, 2.5495] |
| mbs_3k | dagreedy | 1097.1 [1087.3, 1122.7] | 152.5 [151.0, 155.8] | 89.6 [89.3, 90.0] | 0.0711 [0.0670, 0.0759] |
| mbs_3k | ilp_restart | 1062.4 [1049.5, 1075.4] | 139.0 [137.0, 141.8] | 89.6 [89.3, 90.0] | 9.0092 [8.6255, 9.5176] |
| mbs_3k | aco | 1056.1 [1039.2, 1070.2] | 159.5 [156.0, 163.0] | 89.5 [89.3, 89.9] | 24.6107 [24.2418, 25.3196] |
| mbs_3k | aco_nophero | 1147.9 [1137.3, 1162.5] | 176.5 [172.0, 178.8] | 89.5 [89.3, 89.9] | 27.7416 [27.1721, 28.2473] |


coverable area (% of total): solarPlant 98.9 [98.6, 99.6]; BigBen 99.6 [99.4, 99.8]; mbs_3k 94.2 [93.9, 94.7]

reachable candidates, min to max: solarPlant 225 to 225; BigBen 844 to 844; mbs_3k 1758 to 1758

| mesh | method (median counters) | insertion_evals | gain_updates | steps | ants | plans | pruned | two_opt_evals | two_opt_moves |
|---|---|---|---|---|---|---|---|---|---|
| solarPlant | greedy2p | 166725 | 1510 | 0 | 0 | 0 | 0 | 1639 | 3 |
| solarPlant | ilp2opt | 0 | 0 | 0 | 0 | 0 | 0 | 135 | 10 |
| solarPlant | ilp_lkh | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| solarPlant | dagreedy | 166725 | 1522 | 0 | 0 | 0 | 0 | 1442 | 2 |
| solarPlant | ilp_restart | 0 | 0 | 0 | 0 | 1000 | 0 | 2767417 | 26178 |
| solarPlant | aco | 0 | 0 | 41878 | 1000 | 0 | 1940 | 2946548 | 18786 |
| solarPlant | aco_nophero | 0 | 0 | 45550 | 1000 | 0 | 2490 | 4766394 | 52050 |
| BigBen | greedy2p | 2667040 | 4132 | 0 | 0 | 0 | 0 | 6318 | 4 |
| BigBen | ilp2opt | 0 | 0 | 0 | 0 | 0 | 0 | 305 | 13 |
| BigBen | ilp_lkh | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| BigBen | dagreedy | 2700800 | 4130 | 0 | 0 | 0 | 0 | 6640 | 4 |
| BigBen | ilp_restart | 0 | 0 | 0 | 0 | 1000 | 0 | 13993160 | 51186 |
| BigBen | aco | 0 | 0 | 89444 | 1000 | 0 | 4212 | 19535974 | 57844 |
| BigBen | aco_nophero | 0 | 0 | 100060 | 1000 | 0 | 5462 | 28809806 | 136971 |
| mbs_3k | greedy2p | 19645650 | 14566 | 0 | 0 | 0 | 0 | 36267 | 12 |
| mbs_3k | ilp2opt | 0 | 0 | 0 | 0 | 0 | 0 | 948 | 39 |
| mbs_3k | ilp_lkh | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| mbs_3k | dagreedy | 20308416 | 14566 | 0 | 0 | 0 | 0 | 37443 | 12 |
| mbs_3k | ilp_restart | 0 | 0 | 0 | 0 | 1000 | 0 | 64604420 | 114263 |
| mbs_3k | aco | 0 | 0 | 175676 | 1000 | 0 | 9072 | 102600320 | 163806 |
| mbs_3k | aco_nophero | 0 | 0 | 189966 | 1000 | 0 | 10682 | 133892346 | 317938 |


ILP status over the instances: optimal 90

## Tests

| metric | mesh | a | b | test | n | median a-b | effect | p | p Holm |
|---|---|---|---|---|---|---|---|---|---|
| length | solarPlant | dagreedy | greedy2p | wilcoxon | 30 | -29.08 | -0.98 | 1.86e-08 | 2.42e-07 |
| length | solarPlant | dagreedy | ilp2opt | wilcoxon | 30 | -13.05 | -0.74 | 1.89e-04 | 1.32e-03 |
| length | solarPlant | dagreedy | ilp_lkh | wilcoxon | 30 | 3.01 | 0.22 | 3.09e-01 | 5.94e-01 |
| length | solarPlant | aco | ilp2opt | wilcoxon | 30 | -52.30 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | ilp_lkh | wilcoxon | 30 | -38.18 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | ilp_restart | wilcoxon | 30 | -38.18 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | dagreedy | wilcoxon | 30 | -38.52 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | aco_nophero | wilcoxon | 30 | -35.84 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco_nophero | ilp_restart | wilcoxon | 30 | -1.59 | -0.27 | 1.98e-01 | 5.94e-01 |
| length | BigBen | dagreedy | greedy2p | wilcoxon | 30 | -44.63 | -0.97 | 4.66e-08 | 5.12e-07 |
| length | BigBen | dagreedy | ilp2opt | wilcoxon | 30 | 5.11 | 0.23 | 2.80e-01 | 5.94e-01 |
| length | BigBen | dagreedy | ilp_lkh | wilcoxon | 30 | 36.53 | 1.00 | 3.73e-09 | 5.59e-08 |
| length | BigBen | aco | ilp2opt | wilcoxon | 30 | -41.73 | -1.00 | 3.73e-09 | 5.59e-08 |
| length | BigBen | aco | ilp_lkh | wilcoxon | 30 | -13.13 | -0.70 | 4.18e-04 | 2.51e-03 |
| length | BigBen | aco | ilp_restart | wilcoxon | 30 | -25.16 | -0.97 | 3.54e-08 | 4.25e-07 |
| length | BigBen | aco | dagreedy | wilcoxon | 30 | -49.41 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco | aco_nophero | wilcoxon | 30 | -86.82 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco_nophero | ilp_restart | wilcoxon | 30 | 59.59 | 1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | dagreedy | greedy2p | wilcoxon | 30 | -38.38 | -0.94 | 1.64e-07 | 1.64e-06 |
| length | mbs_3k | dagreedy | ilp2opt | wilcoxon | 30 | 15.47 | 0.66 | 1.04e-03 | 5.19e-03 |
| length | mbs_3k | dagreedy | ilp_lkh | wilcoxon | 30 | 64.70 | 1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco | ilp2opt | wilcoxon | 30 | -30.93 | -0.87 | 3.79e-06 | 3.41e-05 |
| length | mbs_3k | aco | ilp_lkh | wilcoxon | 30 | 18.07 | 0.84 | 1.06e-05 | 8.49e-05 |
| length | mbs_3k | aco | ilp_restart | wilcoxon | 30 | -4.37 | -0.38 | 7.32e-02 | 2.93e-01 |
| length | mbs_3k | aco | dagreedy | wilcoxon | 30 | -47.17 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco | aco_nophero | wilcoxon | 30 | -90.68 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco_nophero | ilp_restart | wilcoxon | 30 | 84.95 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | dagreedy | greedy2p | wilcoxon | 30 | 0.00 | 0.18 | 4.66e-01 | 9.44e-01 |
| viewpoints | solarPlant | dagreedy | ilp2opt | wilcoxon | 30 | 3.50 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | dagreedy | ilp_lkh | wilcoxon | 30 | 3.50 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | ilp2opt | wilcoxon | 30 | 3.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | ilp_lkh | wilcoxon | 30 | 3.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | ilp_restart | wilcoxon | 30 | 3.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | dagreedy | wilcoxon | 30 | -0.50 | -0.24 | 3.15e-01 | 9.44e-01 |
| viewpoints | solarPlant | aco | aco_nophero | wilcoxon | 30 | -2.00 | -1.00 | 3.73e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco_nophero | ilp_restart | wilcoxon | 30 | 5.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | dagreedy | greedy2p | wilcoxon | 30 | 1.00 | 0.73 | 9.07e-04 | 3.63e-03 |
| viewpoints | BigBen | dagreedy | ilp2opt | wilcoxon | 30 | 7.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | dagreedy | ilp_lkh | wilcoxon | 30 | 7.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | aco | ilp2opt | wilcoxon | 30 | 7.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | aco | ilp_lkh | wilcoxon | 30 | 7.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | aco | ilp_restart | wilcoxon | 30 | 7.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | aco | dagreedy | wilcoxon | 30 | 0.50 | 0.04 | 8.67e-01 | 9.44e-01 |
| viewpoints | BigBen | aco | aco_nophero | wilcoxon | 30 | -10.00 | -1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | aco_nophero | ilp_restart | wilcoxon | 30 | 18.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | dagreedy | greedy2p | wilcoxon | 30 | 2.00 | 0.77 | 9.34e-05 | 4.67e-04 |
| viewpoints | mbs_3k | dagreedy | ilp2opt | wilcoxon | 30 | 14.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | dagreedy | ilp_lkh | wilcoxon | 30 | 14.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | aco | ilp2opt | wilcoxon | 30 | 20.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | aco | ilp_lkh | wilcoxon | 30 | 20.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | aco | ilp_restart | wilcoxon | 30 | 20.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | aco | dagreedy | wilcoxon | 30 | 5.00 | 0.98 | 1.12e-08 | 6.71e-08 |
| viewpoints | mbs_3k | aco | aco_nophero | wilcoxon | 30 | -16.50 | -1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | aco_nophero | ilp_restart | wilcoxon | 30 | 36.00 | 1.00 | 1.86e-09 | 5.03e-08 |

