# N5 independent post-lock physics assessment

**Finite-time comparison passed. N5 advancement failed at all nine couplings. Stop before N10 and N15.** Each point failed the same three absolute sector energies and two nontrivial gaps at the primary grid. The dominant discrepancy is the short-time trial-state bias visible in independent ED.

Used only the authorized N5 r1 aggregates under RUN_N5.json, frozen MC 1e6bd982402fdf9d95c269e3924c095bbb377666 and ED ec4f070c0cfadd6fc986064eb0a03fbf35aa8343 (FuzzifiED 2.0.1). All 144 MC rows and 72 ED time/label rows were present. No flags or missing targets. All nine V1,h combinations, four MC grids and four labels included. I recomputed diagonal ratios, signed gaps, matrix comparisons and grid changes, checking SEs against covariance diagonals and gap variances including covariance with L0+. Jackknife biases and deletion support use the retained summaries. Individual blocks are unavailable for re-estimation.

## Frozen checks

* Maximum ED eigenpair/sector residual 5.834e−14 and time check 3.553e−14, both below 1e−9. All 144 support flags passed. Central G diagonals spanned 0.8430–1.2422 and minimum phase was 0.99998395 after scalar integration.
* All 576 G and 576 K entries passed precision and matching-beta agreement, including symmetry zeros. Maximum SE was 0.009422 and 0.09231 respectively, versus limits 0.01 and 0.25. Maximum absolute discrepancies were 0.02401 and 0.20937.
* All 144 energies and 108 nontrivial signed gaps passed precision, bias and finite-time agreement (4 SE + 0.05). SE ranges were 0.00409–0.01960 and 0.00354–0.01235. Maximum absolute bias/SE was 0.00770. Maximum absolute MC minus finite ED deviations were 0.02783 and 0.02357. No nontrivial gap was unresolved. The 36 identically zero self-gaps are retained and excluded from nontrivial counts.
* Both step halvings and fine-step beta change each passed 36/36 energies and 27/27 nontrivial gaps using independent quadrature SEs. The closest beta test, point 2 L0−, used 98.57% of its allowance. Short-interval stability does not establish convergence.

## Primary beta 0.02, dt 0.00125

Against true sector minima with 4 SE + 0.10, only 9/36 energies and 9/27 nontrivial gaps passed. Ranges below are signed across all nine points. Gaps subtract L0+ within each method.

| Label | ED finite minus minimum | MC minus minimum | Energy passes | MC gap minus minimum gap | Gap passes |
|---|---:|---:|---:|---:|---:|
| L0+ | +0.3395 to +0.7522 | +0.3359 to +0.7307 | 0/9 | 0 | reference |
| L0− | +0.4222 to +0.8111 | +0.4219 to +0.8059 | 0/9 | +0.0684 to +0.0923 | 9/9 |
| L1− | +0.0410 to +0.0779 | +0.0395 to +0.0645 | 9/9 | −0.6662 to −0.2964 | 0/9 |
| L2− | +0.1834 to +0.3633 | +0.1872 to +0.3537 | 0/9 | −0.3770 to −0.1487 | 0/9 |

At V1=2, h=3.16, the L1− gap was 9.32154 ± 0.00805 (one MC SE), versus 9.31963 at finite time and 9.76702 between sector minima. The finite L0+ offset exceeds the L1− offset, depressing this gap. Conversely the two L0 offsets partly cancel, so the L0− gap passes despite both absolute energies failing.

The MC estimates track the finite-time Rayleigh quotients. A single projected column per sector retains excited-state contributions. The frozen checks give no indication that phase loss or sampling precision explains the observed minimum discrepancies. These engineering tolerances provide neither simultaneous coverage nor a bound on systematic error. Only four targeted sectors were tested, with L0+ as reference. No complete spectrum, global ground-state assignment or CFT identification follows.
