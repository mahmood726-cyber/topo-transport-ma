**Table 1. Proportion of targets flagged (%), by scenario, target type and check (500 replicates per cell; 95% Monte Carlo interval half-width in brackets omitted for space, see `results/sim_detection.csv`).** M1 hull; M2 hull or nearest-neighbour distance (no topology); M3 package certificate (passes only GOLD or SILVER); M4 GAP label alone.

| Scenario | k | Target | n targets | M1 | M2 | M3 | M4 |
|---|---|---|---|---|---|---|---|
| annulus, inner radius 0.3 | 20 | empty centre (unsafe) | 2000 | 0.1 | 0.8 | 0.8 | 0.0 |
| annulus, inner radius 0.3 | 20 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| annulus, inner radius 0.3 | 20 | safe | 2000 | 42.2 | 42.2 | 26.9 | 0.0 |
| annulus, inner radius 0.3 | 40 | empty centre (unsafe) | 2000 | 0.0 | 3.0 | 3.0 | 0.0 |
| annulus, inner radius 0.3 | 40 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| annulus, inner radius 0.3 | 40 | safe | 2000 | 27.5 | 27.5 | 18.3 | 0.0 |
| annulus, inner radius 0.5 | 20 | empty centre (unsafe) | 2000 | 0.0 | 2.6 | 2.6 | 0.0 |
| annulus, inner radius 0.5 | 20 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| annulus, inner radius 0.5 | 20 | safe | 2000 | 46.0 | 46.0 | 26.0 | 0.0 |
| annulus, inner radius 0.5 | 40 | empty centre (unsafe) | 2000 | 0.0 | 23.0 | 23.0 | 0.1 |
| annulus, inner radius 0.5 | 40 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| annulus, inner radius 0.5 | 40 | safe | 2000 | 29.0 | 29.1 | 18.9 | 0.0 |
| annulus, inner radius 0.7 | 20 | empty centre (unsafe) | 2000 | 0.4 | 8.5 | 8.5 | 0.0 |
| annulus, inner radius 0.7 | 20 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| annulus, inner radius 0.7 | 20 | safe | 2000 | 52.4 | 52.4 | 29.5 | 0.0 |
| annulus, inner radius 0.7 | 40 | empty centre (unsafe) | 2000 | 0.0 | 35.5 | 35.5 | 5.2 |
| annulus, inner radius 0.7 | 40 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| annulus, inner radius 0.7 | 40 | safe | 2000 | 33.9 | 34.0 | 21.9 | 0.1 |
| disc | 20 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| disc | 20 | safe | 2000 | 39.4 | 39.4 | 23.8 | 0.0 |
| disc | 40 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| disc | 40 | safe | 2000 | 26.2 | 26.2 | 16.8 | 0.0 |
| two clusters | 20 | between clusters (unsafe) | 2000 | 4.7 | 4.7 | 4.7 | 0.0 |
| two clusters | 20 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| two clusters | 20 | safe | 2000 | 38.3 | 38.3 | 23.8 | 0.0 |
| two clusters | 40 | between clusters (unsafe) | 2000 | 0.4 | 0.4 | 0.4 | 0.0 |
| two clusters | 40 | outside hull (unsafe) | 1000 | 100.0 | 100.0 | 100.0 | 0.0 |
| two clusters | 40 | safe | 2000 | 25.9 | 25.9 | 16.0 | 0.0 |

**Table 2. Transported-estimate performance (pooled over all ten scenario cells and both k).** Bias = mean(estimate - truth); RMSE; coverage of the nominal 95% Wald interval. `no check` = all targets of that type; `M3 passes`/`M3 flagged` split the same targets by the certificate.

| Effect surface | Target type | Subset | n | Bias | RMSE | Coverage (%) |
|---|---|---|---|---|---|---|
| linear (model correct) | safe | no check | 20000 | -0.001 | 0.078 | 93.6 |
| linear (model correct) | safe | M3 passes | 15566 | -0.001 | 0.072 | 93.7 |
| linear (model correct) | safe | M3 flagged | 4434 | -0.002 | 0.096 | 93.3 |
| linear (model correct) | outside hull | no check | 10000 | -0.001 | 0.203 | 94.0 |
| linear (model correct) | outside hull | M3 passes | 0 | - | - | - |
| linear (model correct) | outside hull | M3 flagged | 10000 | -0.001 | 0.203 | 94.0 |
| linear (model correct) | empty region inside hull | no check | 16000 | -0.002 | 0.052 | 93.8 |
| linear (model correct) | empty region inside hull | M3 passes | 14429 | -0.002 | 0.053 | 93.8 |
| linear (model correct) | empty region inside hull | M3 flagged | 1571 | -0.002 | 0.050 | 93.6 |
| curved (model wrong) | safe | no check | 20000 | -0.004 | 0.112 | 80.0 |
| curved (model wrong) | safe | M3 passes | 15566 | +0.017 | 0.103 | 79.9 |
| curved (model wrong) | safe | M3 flagged | 4434 | -0.079 | 0.139 | 80.3 |
| curved (model wrong) | outside hull | no check | 10000 | -0.759 | 0.839 | 11.4 |
| curved (model wrong) | outside hull | M3 passes | 0 | - | - | - |
| curved (model wrong) | outside hull | M3 flagged | 10000 | -0.759 | 0.839 | 11.4 |
| curved (model wrong) | empty region inside hull | no check | 16000 | +0.193 | 0.210 | 12.6 |
| curved (model wrong) | empty region inside hull | M3 passes | 14429 | +0.193 | 0.210 | 13.5 |
| curved (model wrong) | empty region inside hull | M3 flagged | 1571 | +0.196 | 0.204 | 3.9 |

**Table 3. Real meta-analyses: modifier-cloud topology and leave-one-study-out (LOSO) behaviour of the checks.** Holes = persistent H1 features on the full cloud (confirmed = bootstrap-gated, 100 resamples). Flagged = targets failing the check. z2 = mean squared standardised prediction error (1 is calibrated).

| Dataset : modifier pair | Rows | Studies | Distinct points | H1 features (confirmed) | LOSO targets | Flagged M1 | Flagged M3 | z2 passed M3 | z2 flagged M3 |
|---|---|---|---|---|---|---|---|---|---|
| bcg_worked:ablatxlogbr | 13 | 13 | 13 | 0 (0) | 13 | 7 | 4 | 0.58 | 5.06 |
| dat.bangertdrowns2004:yearxlength | 46 | 46 | 39 | 5 (0) | 46 | 4 | 4 | 1.19 | 0.07 |
| dat.kalaian1996:yearxhrs | 65 | 65 | 27 | 3 (0) | 65 | 3 | 2 | 0.79 | 0.31 |
| dat.tannersmith2016:aget1xaget2 | 113 | 17 | 20 | 0 (0) | 113 | 23 | 23 | 1.16 | 1.10 |
| dat.tannersmith2016:aget1xpropmale | 113 | 17 | 26 | 9 (1) | 113 | 32 | 32 | 1.19 | 0.97 |
| dat.tannersmith2016:aget2xpropmale | 113 | 17 | 26 | 7 (0) | 113 | 22 | 22 | 1.11 | 1.45 |
| All pairs pooled | | | | | 463 | 91 | 87 | 1.08 | 1.26 |
