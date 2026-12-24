# TV5 real-mesh study

Chosen on the tuning mesh: `{"lam": 1.0, "aco": {"n_ants": 20, "n_iter": 50, "alpha": 2.0, "beta": 4.0, "rho": 0.3, "local_search": true}, "lkh": {"runs": 10, "seed": 1}}`

## R1 tuning

| parameter | value | length (m) | viewpoints |
|---|---|---|---|
| lam | 0.0 | 123.13 [121.09, 126.86] | 14.0 [14.0, 14.0] |
| lam | 0.25 | 114.60 [109.23, 118.74] | 14.0 [13.2, 15.0] |
| lam | 0.5 | 116.06 [111.17, 120.05] | 14.5 [14.0, 15.0] |
| lam | 1.0 | 111.21 [108.32, 115.39] | 15.0 [14.2, 15.0] |
| lam | 2.0 | 111.71 [110.00, 116.21] | 16.0 [15.2, 16.0] |
| lam | 4.0 | 114.12 [112.21, 116.40] | 18.0 [17.2, 19.0] |
| lam | 8.0 | 114.90 [113.03, 121.65] | 21.5 [20.0, 22.8] |
| lam | 16.0 | 119.61 [116.05, 122.80] | 24.5 [23.2, 25.0] |
| lam | 32.0 | 120.55 [116.93, 121.90] | 26.0 [24.5, 26.8] |
| lam | 64.0 | 122.89 [121.52, 125.90] | 28.0 [27.2, 29.0] |
| beta | 1.0 | 108.67 [107.40, 109.59] | 17.0 [15.5, 17.8] |
| beta | 2.0 | 104.88 [104.25, 107.87] | 15.0 [14.2, 16.0] |
| beta | 4.0 | 103.58 [101.63, 107.82] | 15.0 [14.0, 15.8] |
| rho | 0.05 | 105.00 [102.36, 107.75] | 16.0 [15.0, 16.8] |
| rho | 0.1 | 103.58 [101.63, 107.82] | 15.0 [14.0, 15.8] |
| rho | 0.3 | 101.47 [98.35, 105.04] | 14.0 [14.0, 15.8] |
| alpha | 1.0 | 101.47 [98.35, 105.04] | 14.0 [14.0, 15.8] |
| alpha | 2.0 | 99.07 [98.30, 102.86] | 15.0 [14.0, 15.0] |
| alpha | 0.0 | 107.34 [104.42, 109.38] | 16.0 [15.2, 16.0] |
| local_search | False | 142.44 [135.49, 146.22] | 14.5 [14.0, 15.0] |


## R2 main comparison, median [q1, q3]

| mesh | method | length (m) | viewpoints | coverage of total (%) | time (s) |
|---|---|---|---|---|---|
| solarPlant | greedy2p | 395.9 [382.8, 404.3] | 41.0 [39.2, 41.8] | 92.1 [91.4, 93.4] | 0.0037 [0.0032, 0.0044] |
| solarPlant | ilp2opt | 378.9 [371.8, 395.3] | 38.0 [36.0, 39.0] | 92.4 [91.4, 93.4] | 0.0445 [0.0309, 0.0826] |
| solarPlant | ilp_lkh | 372.3 [357.7, 380.6] | 38.0 [36.0, 39.0] | 92.4 [91.4, 93.4] | 0.0663 [0.0524, 0.1120] |
| solarPlant | dagreedy | 366.7 [356.4, 378.2] | 41.0 [39.0, 41.0] | 92.1 [91.4, 93.2] | 0.0041 [0.0038, 0.0047] |
| solarPlant | ilp_restart | 372.3 [357.7, 380.6] | 38.0 [36.0, 39.0] | 92.4 [91.4, 93.4] | 1.4158 [1.3651, 1.4647] |
| solarPlant | aco | 337.8 [331.0, 347.7] | 41.0 [39.0, 41.8] | 92.1 [91.1, 93.2] | 3.6446 [3.5493, 3.8642] |
| solarPlant | aco_nophero | 362.1 [355.8, 372.1] | 42.0 [40.0, 43.0] | 92.1 [91.1, 93.2] | 4.6201 [4.3279, 4.9535] |
| BigBen | greedy2p | 649.4 [638.6, 670.9] | 75.0 [73.0, 77.0] | 72.3 [71.2, 72.8] | 0.0072 [0.0066, 0.0082] |
| BigBen | ilp2opt | 629.4 [614.4, 639.7] | 73.0 [71.2, 75.0] | 72.2 [71.2, 72.9] | 0.0204 [0.0172, 0.0724] |
| BigBen | ilp_lkh | 595.4 [577.9, 604.4] | 73.0 [71.2, 75.0] | 72.2 [71.2, 72.9] | 0.0889 [0.0609, 0.1271] |
| BigBen | dagreedy | 639.6 [623.0, 659.6] | 75.0 [74.0, 77.0] | 72.3 [71.2, 72.9] | 0.0080 [0.0072, 0.0090] |
| BigBen | ilp_restart | 607.0 [591.8, 616.1] | 73.0 [71.2, 75.0] | 72.2 [71.2, 72.9] | 3.0907 [2.9300, 3.2221] |
| BigBen | aco | 582.1 [568.8, 595.3] | 75.0 [73.0, 77.0] | 72.2 [71.1, 72.9] | 7.2093 [6.9485, 7.4766] |
| BigBen | aco_nophero | 611.2 [594.1, 623.3] | 76.0 [74.2, 78.8] | 72.2 [71.1, 72.8] | 8.0645 [7.9176, 8.3990] |
| mbs_3k | greedy2p | 808.5 [775.3, 853.7] | 83.0 [80.2, 86.5] | 50.3 [49.0, 50.8] | 0.0083 [0.0078, 0.0094] |
| mbs_3k | ilp2opt | 791.2 [765.5, 829.3] | 82.0 [80.0, 85.5] | 50.2 [49.0, 50.7] | 0.0903 [0.0620, 0.1291] |
| mbs_3k | ilp_lkh | 760.1 [726.4, 797.5] | 82.0 [80.0, 85.5] | 50.2 [49.0, 50.7] | 0.1658 [0.1495, 0.1841] |
| mbs_3k | dagreedy | 795.8 [768.9, 829.3] | 83.0 [81.0, 87.5] | 50.2 [49.1, 50.8] | 0.0095 [0.0087, 0.0107] |
| mbs_3k | ilp_restart | 766.5 [732.5, 811.0] | 82.0 [80.0, 85.5] | 50.2 [49.0, 50.7] | 3.7954 [3.6610, 3.9759] |
| mbs_3k | aco | 733.4 [708.4, 761.0] | 84.0 [81.0, 87.2] | 50.2 [49.0, 50.7] | 8.0307 [7.6638, 8.6137] |
| mbs_3k | aco_nophero | 758.5 [731.8, 789.7] | 85.0 [82.0, 87.8] | 50.2 [49.0, 50.7] | 9.0532 [8.7402, 9.8017] |


coverable area (% of total): solarPlant 96.8 [95.8, 97.8]; BigBen 76.0 [74.8, 76.6]; mbs_3k 52.8 [51.5, 53.3]

reachable candidates, min to max: solarPlant 150 to 150; BigBen 150 to 150; mbs_3k 150 to 150

| mesh | method (median counters) | insertion_evals | gain_updates | steps | ants | plans | pruned | two_opt_evals | two_opt_moves |
|---|---|---|---|---|---|---|---|---|---|
| solarPlant | greedy2p | 123000 | 1010 | 0 | 0 | 0 | 0 | 1558 | 2 |
| solarPlant | ilp2opt | 0 | 0 | 0 | 0 | 0 | 0 | 140 | 9 |
| solarPlant | ilp_lkh | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| solarPlant | dagreedy | 123000 | 1017 | 0 | 0 | 0 | 0 | 1598 | 2 |
| solarPlant | ilp_restart | 0 | 0 | 0 | 0 | 1000 | 0 | 3277785 | 28688 |
| solarPlant | aco | 0 | 0 | 42481 | 1000 | 0 | 1561 | 2857573 | 16668 |
| solarPlant | aco_nophero | 0 | 0 | 46052 | 1000 | 0 | 2448 | 4926548 | 53059 |
| BigBen | greedy2p | 416250 | 744 | 0 | 0 | 0 | 0 | 7558 | 4 |
| BigBen | ilp2opt | 0 | 0 | 0 | 0 | 0 | 0 | 362 | 15 |
| BigBen | ilp_lkh | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| BigBen | dagreedy | 416250 | 745 | 0 | 0 | 0 | 0 | 7773 | 4 |
| BigBen | ilp_restart | 0 | 0 | 0 | 0 | 1000 | 0 | 14485572 | 53508 |
| BigBen | aco | 0 | 0 | 77244 | 1000 | 0 | 1234 | 14400096 | 41126 |
| BigBen | aco_nophero | 0 | 0 | 79664 | 1000 | 0 | 2520 | 18500080 | 107100 |
| mbs_3k | greedy2p | 510525 | 1248 | 0 | 0 | 0 | 0 | 9597 | 7 |
| mbs_3k | ilp2opt | 0 | 0 | 0 | 0 | 0 | 0 | 428 | 20 |
| mbs_3k | ilp_lkh | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| mbs_3k | dagreedy | 510450 | 1241 | 0 | 0 | 0 | 0 | 11220 | 6 |
| mbs_3k | ilp_restart | 0 | 0 | 0 | 0 | 1000 | 0 | 20011223 | 67024 |
| mbs_3k | aco | 0 | 0 | 84862 | 1000 | 0 | 1104 | 17571618 | 43044 |
| mbs_3k | aco_nophero | 0 | 0 | 86944 | 1000 | 0 | 1946 | 24711464 | 125659 |


ILP status over the instances: optimal 90

## Tests

| metric | mesh | a | b | test | n | median a-b | effect | p | p Holm |
|---|---|---|---|---|---|---|---|---|---|
| length | solarPlant | dagreedy | greedy2p | wilcoxon | 30 | -25.88 | -1.00 | 3.73e-09 | 5.03e-08 |
| length | solarPlant | dagreedy | ilp2opt | wilcoxon | 30 | -16.72 | -0.86 | 5.14e-06 | 4.63e-05 |
| length | solarPlant | dagreedy | ilp_lkh | wilcoxon | 30 | 0.18 | -0.15 | 4.90e-01 | 9.80e-01 |
| length | solarPlant | aco | ilp2opt | wilcoxon | 30 | -43.21 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | ilp_lkh | wilcoxon | 30 | -28.38 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | ilp_restart | wilcoxon | 30 | -28.67 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | dagreedy | wilcoxon | 30 | -28.64 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco | aco_nophero | wilcoxon | 30 | -23.60 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | solarPlant | aco_nophero | ilp_restart | wilcoxon | 30 | -6.65 | -0.54 | 8.14e-03 | 3.26e-02 |
| length | BigBen | dagreedy | greedy2p | wilcoxon | 30 | -14.05 | -0.69 | 5.05e-04 | 3.03e-03 |
| length | BigBen | dagreedy | ilp2opt | wilcoxon | 30 | 11.82 | 0.73 | 2.32e-04 | 1.62e-03 |
| length | BigBen | dagreedy | ilp_lkh | wilcoxon | 30 | 45.97 | 1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco | ilp2opt | wilcoxon | 30 | -45.46 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco | ilp_lkh | wilcoxon | 30 | -12.31 | -0.91 | 9.98e-07 | 9.98e-06 |
| length | BigBen | aco | ilp_restart | wilcoxon | 30 | -25.10 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco | dagreedy | wilcoxon | 30 | -57.44 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco | aco_nophero | wilcoxon | 30 | -27.79 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | BigBen | aco_nophero | ilp_restart | wilcoxon | 30 | 6.24 | 0.41 | 4.97e-02 | 1.49e-01 |
| length | mbs_3k | dagreedy | greedy2p | wilcoxon | 30 | -13.98 | -0.74 | 1.89e-04 | 1.51e-03 |
| length | mbs_3k | dagreedy | ilp2opt | wilcoxon | 30 | -7.60 | -0.06 | 7.77e-01 | 9.80e-01 |
| length | mbs_3k | dagreedy | ilp_lkh | wilcoxon | 30 | 34.87 | 0.98 | 1.30e-08 | 1.43e-07 |
| length | mbs_3k | aco | ilp2opt | wilcoxon | 30 | -64.99 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco | ilp_lkh | wilcoxon | 30 | -24.96 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco | ilp_restart | wilcoxon | 30 | -32.62 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco | dagreedy | wilcoxon | 30 | -60.89 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco | aco_nophero | wilcoxon | 30 | -26.30 | -1.00 | 1.86e-09 | 5.03e-08 |
| length | mbs_3k | aco_nophero | ilp_restart | wilcoxon | 30 | -8.62 | -0.61 | 2.77e-03 | 1.38e-02 |
| viewpoints | solarPlant | dagreedy | greedy2p | wilcoxon | 30 | 0.00 | 0.14 | 5.90e-01 | 1.00e+00 |
| viewpoints | solarPlant | dagreedy | ilp2opt | wilcoxon | 30 | 2.50 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | dagreedy | ilp_lkh | wilcoxon | 30 | 2.50 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | ilp2opt | wilcoxon | 30 | 2.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | ilp_lkh | wilcoxon | 30 | 2.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | ilp_restart | wilcoxon | 30 | 2.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | solarPlant | aco | dagreedy | wilcoxon | 30 | 0.00 | -0.20 | 4.28e-01 | 1.00e+00 |
| viewpoints | solarPlant | aco | aco_nophero | wilcoxon | 30 | -1.00 | -0.85 | 3.23e-05 | 2.58e-04 |
| viewpoints | solarPlant | aco_nophero | ilp_restart | wilcoxon | 30 | 4.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | BigBen | dagreedy | greedy2p | wilcoxon | 30 | 0.00 | 0.53 | 7.79e-02 | 3.90e-01 |
| viewpoints | BigBen | dagreedy | ilp2opt | wilcoxon | 30 | 2.00 | 1.00 | 3.73e-09 | 7.08e-08 |
| viewpoints | BigBen | dagreedy | ilp_lkh | wilcoxon | 30 | 2.00 | 1.00 | 3.73e-09 | 7.08e-08 |
| viewpoints | BigBen | aco | ilp2opt | wilcoxon | 30 | 2.00 | 1.00 | 7.45e-09 | 1.27e-07 |
| viewpoints | BigBen | aco | ilp_lkh | wilcoxon | 30 | 2.00 | 1.00 | 7.45e-09 | 1.27e-07 |
| viewpoints | BigBen | aco | ilp_restart | wilcoxon | 30 | 2.00 | 1.00 | 7.45e-09 | 1.27e-07 |
| viewpoints | BigBen | aco | dagreedy | wilcoxon | 30 | 0.00 | 0.06 | 8.33e-01 | 1.00e+00 |
| viewpoints | BigBen | aco | aco_nophero | wilcoxon | 30 | -1.00 | -0.84 | 5.53e-05 | 3.87e-04 |
| viewpoints | BigBen | aco_nophero | ilp_restart | wilcoxon | 30 | 3.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| viewpoints | mbs_3k | dagreedy | greedy2p | wilcoxon | 30 | 0.00 | 0.60 | 3.52e-02 | 2.11e-01 |
| viewpoints | mbs_3k | dagreedy | ilp2opt | wilcoxon | 30 | 1.00 | 1.00 | 1.19e-07 | 1.31e-06 |
| viewpoints | mbs_3k | dagreedy | ilp_lkh | wilcoxon | 30 | 1.00 | 1.00 | 1.19e-07 | 1.31e-06 |
| viewpoints | mbs_3k | aco | ilp2opt | wilcoxon | 30 | 1.00 | 1.00 | 7.45e-09 | 1.27e-07 |
| viewpoints | mbs_3k | aco | ilp_lkh | wilcoxon | 30 | 1.00 | 1.00 | 7.45e-09 | 1.27e-07 |
| viewpoints | mbs_3k | aco | ilp_restart | wilcoxon | 30 | 1.00 | 1.00 | 7.45e-09 | 1.27e-07 |
| viewpoints | mbs_3k | aco | dagreedy | wilcoxon | 30 | 0.00 | 0.37 | 1.27e-01 | 5.07e-01 |
| viewpoints | mbs_3k | aco | aco_nophero | wilcoxon | 30 | -1.00 | -0.90 | 2.19e-05 | 1.97e-04 |
| viewpoints | mbs_3k | aco_nophero | ilp_restart | wilcoxon | 30 | 2.00 | 1.00 | 1.86e-09 | 5.03e-08 |
| length (fixed) | solarPlant | aco | ilp2opt | wilcoxon one-sample | 30 | -40.48 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | solarPlant | aco | ilp_lkh | wilcoxon one-sample | 30 | -19.21 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | solarPlant | aco | dagreedy | wilcoxon one-sample | 30 | -9.66 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | solarPlant | aco | ilp_restart | mann-whitney | 30 | -19.21 | -1.00 | 1.60e-11 | 2.88e-10 |
| length (fixed) | solarPlant | aco | aco_nophero | mann-whitney | 30 | -22.33 | -1.00 | 3.02e-11 | 4.69e-10 |
| length (fixed) | solarPlant | aco, 20 it | ilp_restart | mann-whitney | 30 | -12.02 | -1.00 | 1.60e-11 | 2.88e-10 |
| length (fixed) | BigBen | aco | ilp2opt | wilcoxon one-sample | 30 | -58.83 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | BigBen | aco | ilp_lkh | wilcoxon one-sample | 30 | -26.14 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | BigBen | aco | dagreedy | wilcoxon one-sample | 30 | -47.47 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | BigBen | aco | ilp_restart | mann-whitney | 30 | -37.76 | -1.00 | 3.02e-11 | 4.69e-10 |
| length (fixed) | BigBen | aco | aco_nophero | mann-whitney | 30 | -34.37 | -1.00 | 3.02e-11 | 4.69e-10 |
| length (fixed) | BigBen | aco, 20 it | ilp_restart | mann-whitney | 30 | -19.73 | -0.99 | 5.49e-11 | 6.04e-10 |
| length (fixed) | mbs_3k | aco | ilp2opt | wilcoxon one-sample | 30 | -28.81 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | mbs_3k | aco | ilp_lkh | wilcoxon one-sample | 30 | -13.53 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | mbs_3k | aco | dagreedy | wilcoxon one-sample | 30 | -23.66 | -1.00 | 1.86e-09 | 1.68e-08 |
| length (fixed) | mbs_3k | aco | ilp_restart | mann-whitney | 30 | -15.90 | -1.00 | 2.93e-11 | 4.69e-10 |
| length (fixed) | mbs_3k | aco | aco_nophero | mann-whitney | 30 | -24.39 | -1.00 | 3.02e-11 | 4.69e-10 |
| length (fixed) | mbs_3k | aco, 20 it | ilp_restart | mann-whitney | 30 | -10.30 | -0.95 | 2.80e-10 | 2.80e-09 |


## R3 fixed instance (candidate seed 0), 30 solver seeds

| mesh | greedy2p | ilp2opt | ilp_lkh | dagreedy | ilp_restart | aco | aco_nophero |
|---|---|---|---|---|---|---|---|
| solarPlant | 383.5 | 377.1 | 355.8 | 346.2 | 355.8 [355.8, 355.8] | 336.6 [334.4, 339.1] | 358.9 [356.6, 360.8] |
| BigBen | 649.2 | 642.2 | 609.5 | 630.8 | 621.1 [619.2, 625.8] | 583.4 [580.2, 586.8] | 617.7 [613.8, 620.1] |
| mbs_3k | 748.7 | 738.6 | 723.3 | 733.4 | 725.7 [725.0, 725.8] | 709.8 [705.6, 712.7] | 734.2 [730.9, 735.7] |


| mesh | method | 1 it | 5 it | 10 it | 20 it | 50 it |
|---|---|---|---|---|---|---|
| solarPlant | aco | 375.3 | 364.2 | 357.9 | 343.8 | 336.6 |
| solarPlant | aco_nophero | 375.3 | 366.7 | 364.8 | 362.0 | 358.9 |
| BigBen | aco | 640.7 | 626.1 | 620.2 | 601.4 | 583.4 |
| BigBen | aco_nophero | 640.7 | 629.0 | 625.9 | 624.5 | 617.7 |
| mbs_3k | aco | 761.8 | 743.0 | 737.4 | 715.4 | 709.8 |
| mbs_3k | aco_nophero | 761.8 | 743.3 | 741.0 | 736.8 | 734.2 |


## R4 gap to the exact joint optimum (%), instances with a zero-length optimum skipped

| mesh | method | gap % median [q1, q3] | max | at optimum |
|---|---|---|---|---|
| solarPlant | exact2p | 0.00 [0.00, 2.27] | 20.23 | 20/30 |
| solarPlant | greedy2p | 9.46 [6.32, 19.56] | 33.29 | 1/30 |
| solarPlant | ilp2opt | 9.03 [5.57, 18.11] | 33.77 | 3/30 |
| solarPlant | ilp_lkh | 8.15 [4.18, 16.61] | 32.38 | 4/30 |
| solarPlant | dagreedy | 5.69 [1.07, 7.54] | 12.34 | 5/30 |
| solarPlant | ilp_restart | 8.15 [4.18, 16.61] | 32.38 | 4/30 |
| solarPlant | aco | 0.00 [-0.00, 0.00] | 6.61 | 27/30 |
| solarPlant | aco_nophero | 0.00 [-0.00, 0.00] | 0.16 | 29/30 |
| BigBen | exact2p | 0.57 [0.00, 3.59] | 11.47 | 13/30 |
| BigBen | greedy2p | 7.39 [3.86, 10.08] | 14.37 | 3/30 |
| BigBen | ilp2opt | 7.39 [4.06, 10.02] | 17.70 | 3/30 |
| BigBen | ilp_lkh | 6.52 [3.76, 8.97] | 14.37 | 3/30 |
| BigBen | dagreedy | 3.69 [0.29, 7.77] | 16.06 | 8/30 |
| BigBen | ilp_restart | 6.52 [3.76, 8.97] | 14.37 | 3/30 |
| BigBen | aco | 0.00 [-0.00, 0.49] | 4.30 | 21/30 |
| BigBen | aco_nophero | 0.00 [-0.00, 0.00] | 4.02 | 23/30 |
| mbs_3k | exact2p | 0.67 [0.00, 5.95] | 28.31 | 12/30 |
| mbs_3k | greedy2p | 7.67 [2.51, 12.12] | 28.56 | 3/30 |
| mbs_3k | ilp2opt | 8.83 [2.19, 13.96] | 36.96 | 3/30 |
| mbs_3k | ilp_lkh | 7.13 [2.19, 13.27] | 28.31 | 3/30 |
| mbs_3k | dagreedy | 3.43 [0.84, 9.25] | 31.00 | 6/30 |
| mbs_3k | ilp_restart | 7.13 [2.19, 13.27] | 28.31 | 3/30 |
| mbs_3k | aco | 0.00 [-0.00, 0.14] | 5.18 | 22/30 |
| mbs_3k | aco_nophero | 0.00 [0.00, 0.15] | 4.65 | 21/30 |


## R5 scaling

| method | V | F | nnz | S | time (s) | peak MB | counters |
|---|---|---|---|---|---|---|---|
| dagreedy | 50 | 225 | 728 | 17 | 0.0011 | 0.04 | {'iterations': 17, 'gain_updates': 707, 'insertion_evals': 6800, 'two_opt_moves': 0, 'two_opt_evals': 119} |
| aco | 50 | 225 | 728 | 18 | 0.0516 | 0.04 | {'ants': 40, 'iterations': 2, 'steps': 769, 'pruned': 41, 'two_opt_moves': 591, 'two_opt_evals': 22381} |
| dagreedy | 100 | 225 | 1445 | 17 | 0.0009 | 0.07 | {'iterations': 17, 'gain_updates': 1410, 'insertion_evals': 13600, 'two_opt_moves': 0, 'two_opt_evals': 119} |
| aco | 100 | 225 | 1445 | 17 | 0.0539 | 0.10 | {'ants': 40, 'iterations': 2, 'steps': 779, 'pruned': 50, 'two_opt_moves': 639, 'two_opt_evals': 24721} |
| dagreedy | 200 | 225 | 3074 | 16 | 0.0011 | 0.12 | {'iterations': 16, 'gain_updates': 3012, 'insertion_evals': 24000, 'two_opt_moves': 0, 'two_opt_evals': 104} |
| aco | 200 | 225 | 3074 | 17 | 0.0577 | 0.35 | {'ants': 40, 'iterations': 2, 'steps': 763, 'pruned': 65, 'two_opt_moves': 601, 'two_opt_evals': 21049} |
| dagreedy | 400 | 225 | 6418 | 14 | 0.0012 | 0.21 | {'iterations': 14, 'gain_updates': 6264, 'insertion_evals': 36400, 'two_opt_moves': 1, 'two_opt_evals': 154} |
| aco | 400 | 225 | 6418 | 15 | 0.0593 | 1.30 | {'ants': 40, 'iterations': 2, 'steps': 715, 'pruned': 57, 'two_opt_moves': 508, 'two_opt_evals': 18391} |
| dagreedy | 800 | 225 | 12739 | 13 | 0.0015 | 0.38 | {'iterations': 13, 'gain_updates': 12433, 'insertion_evals': 62400, 'two_opt_moves': 0, 'two_opt_evals': 65} |
| aco | 800 | 225 | 12739 | 15 | 0.0632 | 5.03 | {'ants': 40, 'iterations': 2, 'steps': 727, 'pruned': 71, 'two_opt_moves': 550, 'two_opt_evals': 17714} |


log-log slopes: dagreedy time 0.12, dagreedy peak_mb 0.85, dagreedy S -0.11, dagreedy cnt_insertion_evals 0.78, dagreedy cnt_gain_updates 1.04, aco time 0.07, aco peak_mb 1.77, aco cnt_steps -0.03
