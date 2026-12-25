# Independent N5 convergence review

**FAIL at all nine points. Stop at N5.** Neither N10 nor N15 is authorized. Only the post-lock n5-r1 set was opened. No new sampling or parameter changes.

## Projection and sampling separate cleanly

ED passes all 180 reference rows. Maximum eigen residual was 5.84e-14 or less and maximum scaled propagation check was 5.23e-14 or less. From the continuous K/G ratios and signed gaps, 52, 45, 41, 5 and 0 of 63 offsets exceed 0.05 in ascending β order. The first two counts are descriptive. At 0.16 every coupling misses the depth requirement. At 0.32 only p1 and p2 miss it (L0+ energy and L1− gap at both, plus L2− gap at p2). At 0.64 all meet it. Maximum exact changes for 0.16→0.32, 0.16→0.64 and 0.32→0.64 are 0.1716, 0.2384 and 0.06676. The last step alone cannot certify three depths.

At 0.04 all full finite targets and matrix entries agree, though 15 local label checks fail across halves and full groups. At 0.08 only six full finite comparisons fail, yet 260/378 full precision checks fail. At 0.16 all 378 fail precision even while all full phase tests pass. One path accounts for up to 35.19% of full diagonal magnitude there. Weight concentration and influence undermine precision before severe phase cancellation appears. At 0.32 and 0.64 the full phase lower bound fails 85 and 162 of 216 labels. Nonpositive G and unstable deletions make ratios or their errors unavailable. Extreme excursions cannot be interpreted as physical shifts.

No QR or log-range failure in 270 tasks. Worst triangular condition 10.475, restored log factors −7.579 to 17.278, trial cancellation bound ratio at most 89.72. The evidence points to inadequate IID importance statistics and later phase cancellation. QR cannot fix these. IID Gaussian draws require no Markov thermalization or burn-in. Finite draws cannot exclude missing rare tails or guarantee reliable jackknife bias and SE near a vanishing denominator.

## Full repetitions against ED

Counts are failures including unavailable tests. Each β covers 54 runs, each p covers 30. Four energies and three nontrivial gaps per run. ED columns count unique offsets over 36 energies and 27 gaps per β, or 20 and 15 per point. Ranges are signed finite minus minimum. MC columns compare to matching finite time. Minimum tests cover 378 axes per deep β or 126 per point. Maxima use available absolute differences. Point p = 3r+c indexes h = (2.844, 3.160, 3.476), V1 = (1.8, 2.0, 2.2), zero based.

| β or p | ED E | ED gap | E offset | gap offset | MC E | MC gap | max finite Δ | min fails | max min Δ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 29 | 23 | 0.02893..0.6497 | -0.5738..0.0569 | 0 | 0 | 0.06473 | - | - |
| 0.08 | 27 | 18 | 0.01525..0.4551 | -0.4205..0.02 | 5 | 1 | 0.1721 | - | - |
| 0.16 | 23 | 18 | 0.004824..0.2449 | -0.2313..-0.006406 | 103 | 86 | 0.5547 | 227 | 0.6657 |
| 0.32 | 2 | 3 | 0.0005684..0.07325 | -0.07079..-0.005724 | 187 | 147 | 84.96 | 334 | 84.94 |
| 0.64 | 0 | 0 | 8.435e-06..0.006492 | -0.006407..-0.0003677 | 206 | 161 | 874.3 | 367 | 874.3 |
| p0 | 9 | 7 | 5.204e-05..0.4358 | -0.343..0.05422 | 50 | 43 | 20.07 | 96 | 20.04 |
| p1 | 10 | 7 | 6.717e-05..0.538 | -0.4484..0.04164 | 56 | 40 | 30.91 | 104 | 30.91 |
| p2 | 11 | 9 | 8.48e-05..0.6497 | -0.5738..0.0175 | 56 | 42 | 14.3 | 109 | 14.3 |
| p3 | 8 | 7 | 2.085e-05..0.3731 | -0.283..0.0569 | 61 | 49 | 621.5 | 106 | 621.5 |
| p4 | 9 | 7 | 2.693e-05..0.4612 | -0.3683..0.05161 | 57 | 40 | 28.01 | 106 | 28.02 |
| p5 | 10 | 6 | 3.403e-05..0.558 | -0.4695..0.03809 | 59 | 49 | 24.13 | 109 | 24.14 |
| p6 | 8 | 6 | 8.435e-06..0.3224 | -0.2376..0.05592 | 52 | 44 | 874.3 | 92 | 874.3 |
| p7 | 8 | 7 | 1.09e-05..0.399 | -0.3081..0.05494 | 54 | 42 | 84.96 | 101 | 84.94 |
| p8 | 8 | 6 | 1.379e-05..0.4832 | -0.3914..0.04802 | 56 | 46 | 96.13 | 105 | 96.13 |

For each matrix, 16 ordered coordinates per full run include symmetry zeros. Δ and SE are scaled by √(Gii Gjj) from ED. 3,597/8,640 entries fail in 159/270 runs. Full finite tests fail 896/1,890 and deep minimum tests fail 928/1,134.

| β or p | G fails | K fails | runs failing | max ΔG | max ΔK | max SE G | max SE K | max QR | log range |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 0 | 0 | 0 | 0.02418 | 0.1676 | 0.0122 | 0.08901 | 8.093 | -0.5603..3.87 |
| 0.08 | 1 | 1 | 1 | 0.05443 | 0.3754 | 0.07715 | 0.3402 | 8.062 | -1.102..5.843 |
| 0.16 | 51 | 133 | 50 | 0.5562 | 2.786 | 0.5581 | 2.743 | 9.36 | -2.131..8.615 |
| 0.32 | 821 | 862 | 54 | 6.422 | 25.65 | 5.924 | 22.53 | 9.458 | -4.01..12.2 |
| 0.64 | 864 | 864 | 54 | 864.3 | 1.042e+04 | 620.2 | 1.068e+04 | 10.47 | -7.579..17.28 |
| p0 | 191 | 202 | 17 | 468.3 | 2775 | 423.1 | 2701 | 9.323 | -6.407..14.2 |
| p1 | 198 | 199 | 17 | 179.9 | 983 | 145.2 | 1283 | 9.36 | -7.142..13.96 |
| p2 | 186 | 200 | 16 | 56.87 | 390.2 | 71.71 | 560.2 | 9.947 | -7.444..13.68 |
| p3 | 197 | 215 | 19 | 325.1 | 1.042e+04 | 383.3 | 1.068e+04 | 10.12 | -5.578..17.28 |
| p4 | 193 | 206 | 18 | 133.9 | 1243 | 206.4 | 2160 | 9.206 | -6.036..16.16 |
| p5 | 197 | 208 | 18 | 456.8 | 3749 | 415 | 3706 | 9.182 | -7.579..14.74 |
| p6 | 189 | 208 | 18 | 864.3 | 8991 | 620.2 | 6475 | 9.458 | -5.654..16.09 |
| p7 | 189 | 207 | 18 | 387.4 | 2994 | 372.3 | 2956 | 9.066 | -5.157..15.31 |
| p8 | 197 | 215 | 18 | 642.4 | 4831 | 289 | 3800 | 10.47 | -5.734..14.57 |

## Local reliability

Each β has 648 group-label rows and 1,134 group-axis tests. Each p has 360 and 630. Group means first half, second half or full. Failure columns overlap. Support includes metric condition. Denominator includes phase. Weight combines G and K ESS and maximum share. Bias and deletion count unavailable checks too. NA counts missing central axes, first full only then all groups. Full SE maxima use available axes.

| β or p | local | support | denominator | weight | precision | bias | deletion | NA full | NA all | max full SE |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 15 | 0 | 0 | 7 | 0 | 0 | 12 | 0 | 0 | 0.02723 |
| 0.08 | 579 | 0 | 4 | 141 | 748 | 0 | 101 | 0 | 0 | 0.138 |
| 0.16 | 648 | 0 | 170 | 512 | 1134 | 3 | 367 | 0 | 0 | 0.5422 |
| 0.32 | 648 | 37 | 601 | 648 | 1134 | 148 | 809 | 4 | 16 | 6351 |
| 0.64 | 648 | 547 | 648 | 648 | 1134 | 795 | 1093 | 130 | 410 | 1339 |
| p0 | 283 | 63 | 160 | 216 | 451 | 96 | 277 | 12 | 40 | 20.56 |
| p1 | 275 | 61 | 161 | 222 | 437 | 113 | 269 | 16 | 42 | 41.8 |
| p2 | 271 | 58 | 156 | 217 | 434 | 91 | 250 | 14 | 48 | 1339 |
| p3 | 290 | 66 | 160 | 212 | 478 | 98 | 252 | 16 | 48 | 215.1 |
| p4 | 283 | 64 | 157 | 216 | 465 | 108 | 268 | 12 | 42 | 125.2 |
| p5 | 278 | 61 | 160 | 224 | 454 | 109 | 252 | 18 | 48 | 59.22 |
| p6 | 291 | 78 | 152 | 217 | 478 | 113 | 263 | 16 | 50 | 14.52 |
| p7 | 284 | 65 | 156 | 207 | 477 | 99 | 273 | 12 | 46 | 6351 |
| p8 | 283 | 68 | 161 | 225 | 476 | 119 | 278 | 18 | 62 | 1326 |

| β or p | phase range | min phase−4SE | min ESS fraction | max share | max cancellation | max relative SE positive G | phase fails | ESS fails | share fails |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 0.9999..1 | 0.9999 | 0.342 | 0.01426 | 7.757 | 0.01892 | 0 | 0 | 7 |
| 0.08 | 0.9974..1 | 0.9892 | 0.01283 | 0.1349 | 5.517 | 0.1391 | 0 | 3 | 141 |
| 0.16 | 0.864..0.9999 | 0.7326 | 0.0008743 | 0.523 | 14.14 | 0.531 | 0 | 125 | 512 |
| 0.32 | -0.2514..0.9999 | -2.181 | 0.0002046 | 0.9162 | 89.72 | 10.33 | 274 | 500 | 648 |
| 0.64 | -0.6198..0.9997 | -3.997 | 0.0002396 | 0.8669 | 62.43 | 147.8 | 484 | 647 | 648 |
| p0 | -0.4118..1 | -3.997 | 0.0005896 | 0.5972 | 22.02 | 10.99 | 84 | 144 | 216 |
| p1 | -0.2876..1 | -2.181 | 0.0002046 | 0.9162 | 89.72 | 6.827 | 83 | 151 | 222 |
| p2 | -0.326..1 | -1.74 | 0.0007187 | 0.5695 | 39.48 | 147.8 | 74 | 139 | 217 |
| p3 | -0.6198..1 | -2.164 | 0.0003934 | 0.739 | 19.5 | 99.58 | 87 | 138 | 212 |
| p4 | -0.4812..1 | -3.61 | 0.0002784 | 0.7622 | 36.87 | 4.216 | 83 | 143 | 216 |
| p5 | -0.4905..1 | -2.171 | 0.0003498 | 0.7529 | 41.91 | 76.74 | 86 | 143 | 224 |
| p6 | -0.5877..1 | -3.47 | 0.0006013 | 0.636 | 23.01 | 106 | 87 | 133 | 217 |
| p7 | -0.4865..1 | -2.402 | 0.0002396 | 0.8669 | 62.43 | 13.94 | 86 | 143 | 207 |
| p8 | -0.5527..1 | -1.731 | 0.0004744 | 0.6572 | 34.39 | 26.38 | 88 | 141 | 225 |

## Independent changes

Cells give failures/required (unavailable differences), then largest available absolute difference. Unavailable SE also fails. Half comparisons use disjoint samples. Every full repetition pair and both steps enter separately. Deep β rows group by earlier endpoint.

| β or p | halves | repeats | dt | deep β |
| --- | --- | --- | --- | --- |
| 0.04 | 0/378 (0), 0.1188 | 0/378 (0), 0.07975 | 0/189 (0), 0.06682 | - |
| 0.08 | 5/378 (0), 0.2994 | 6/378 (0), 0.2127 | 14/189 (0), 0.1847 | - |
| 0.16 | 182/378 (0), 1.603 | 163/378 (0), 0.6438 | 115/189 (0), 0.6165 | 715/756 (134), 874.7 |
| 0.32 | 338/378 (12), 193 | 329/378 (8), 89.84 | 182/189 (4), 89.92 | 370/378 (132), 876.6 |
| 0.64 | 365/378 (226), 318.7 | 370/378 (220), 881.7 | 189/189 (104), 59.42 | - |
| p0 | 96/210 (22), 83.51 | 92/210 (22), 22.87 | 50/105 (10), 24.19 | 118/126 (24), 21.22 |
| p1 | 100/210 (22), 72.18 | 95/210 (28), 20.81 | 55/105 (14), 18.91 | 121/126 (30), 32.35 |
| p2 | 96/210 (24), 32.03 | 85/210 (26), 19.2 | 54/105 (12), 18.95 | 124/126 (28), 14.89 |
| p3 | 105/210 (28), 99.16 | 100/210 (28), 625.5 | 62/105 (14), 10.05 | 122/126 (32), 621.3 |
| p4 | 90/210 (26), 9.734 | 103/210 (20), 30.29 | 50/105 (10), 21.14 | 119/126 (24), 41.92 |
| p5 | 98/210 (24), 318.7 | 101/210 (28), 25.56 | 67/105 (14), 24.32 | 119/126 (36), 42.24 |
| p6 | 102/210 (28), 193 | 97/210 (28), 881.7 | 55/105 (12), 55.09 | 120/126 (32), 876.6 |
| p7 | 102/210 (30), 67.24 | 96/210 (22), 89.84 | 49/105 (10), 89.92 | 123/126 (24), 88.99 |
| p8 | 101/210 (34), 15.67 | 99/210 (26), 92.55 | 58/105 (12), 59.42 | 119/126 (36), 96.37 |

Deep pairs in order 0.16–0.32, 0.16–0.64 and 0.32–0.64 fail 341, 374 and 370 of 378 respectively. Worst differences are 85.04, 874.7 and 876.6. Early adjacent comparisons are descriptive only. Of 1,890 half, 1,890 repeat, 945 dt and 1,134 required depth comparisons, 298, 282, 140 and 384 respectively lack a usable combined SE.

| β | finite fails coarse/fine of 189 each | matrix runs failed of 27 each | full SE unavailable of 378 | all SE unavailable of 1134 | max full E/gap SE |
| --- | --- | --- | --- | --- | --- |
| 0.04 | 0/0 | 0/0 | 0 | 0 | 0.02723/0.01762 |
| 0.08 | 3/3 | 0/1 | 0 | 0 | 0.138/0.0775 |
| 0.16 | 92/97 | 25/25 | 0 | 0 | 0.5038/0.5422 |
| 0.32 | 168/166 | 27/27 | 6 | 26 | 6351/6351 |
| 0.64 | 184/183 | 27/27 | 188 | 610 | 1339/1339 |

Step agreement at 0.04 supports short-time consistency only. At depth both steps fail precision, so their differences cannot isolate discretization bias or demonstrate dt convergence. No pooling or seed selection.

## Arithmetic and scope

MC 61c2b296d4c4a631b4af28261b36e17a09b44dac, ED 87211b6d01a104cd9167f80947003a07f92a430b, reporter f2e9564d340b25cc0aec9ff177800cb28fb2e7f7, SHA256 01bc1336eea1cc55777827f765c998bf025922f014c78a9e397ce5beee4d2431.

Recomputed symmetrized matrices, ratios, phase, covariance diagonals, available gap variances Var(Ej)+Var(E0)−2Cov(Ej,E0), independent quadrature SE and PLAN decisions. Checked 3,240 local rows, 8,640 required matrix entries and 6,615 changes including descriptive ones. Saved support, influence, concentration and jackknife summaries were used directly. Unsaved blocks and paths preclude independent reconstruction of those summaries. All 270 task sets present. Complete row-level failures and unavailable quantities remain in levels (`levels.csv`), paired estimates (`comparison.csv`), matrices (`matrices.csv`) and changes (`changes.csv`).
