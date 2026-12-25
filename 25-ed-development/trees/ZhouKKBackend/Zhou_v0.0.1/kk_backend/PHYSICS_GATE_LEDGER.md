# KK backend physics gate ledger

Frozen input: `Zhou_v0.0.3-freeze` commit `5415431`; N10 eigensystems from
Jobs 2860/2861 at `/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/checkpoints/n10_g0p9437_k32`.
All new jobs and outputs are under
`/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924` on `example-node-384-2`.

| Job | Gate | Evidence | Disposition |
| --- | --- | --- | --- |
| 2869 | First N4 rank-zero integral mapping | Pair `(1,1)` relative residual 0.242 | Failed; stopped N10 |
| 2873 | Separate local/cross pair | Local residual <3e-16; cross `(1,1)` residual 0.504 | Pair component `m` convention isolated |
| 2883 | Reverse pair `m` label | Cross N4 `(0,0)` and `(1,1)` residuals 3.2e-16/2.4e-16 | Source-derived correction |
| 2885 | N4/N6 3-block integral and nonzero rank-one action | Maximum residual 8.20e-16/1.95e-15; old scales 21.991148575/23.038346126 reproduced | Passed |
| 2886 | Four-flavor old versus reindexed pair rank-one `m=0` Terms | N4 112 and N6 440 strings, relative error 0 | Passed |
| 2887 | N10 `(0,0),(0,1)` pilot | Pilot coefficients `[3588.7577,-21.9095]` versus old `[-678.8481,647.4377]`; new full-space vacuum leakage 14.47 | Numerical projection not accepted; no expansion |
| 2894 | Full four-flavor versus `CoupleDecomps` rank-one `m=0` Terms | N4 density/pair errors 1.04e-16/2.08e-16; N6 5.89e-16/1.47e-16 | Operator strings passed |
| 2897 | Old Fock cross-sector `red_q=0` versus `red_q=1` | N4/N6 vacuum Gram and calibration amplitudes equal to roundoff | Flag alone not culprit at these N |
| 2898 | Matched Zhou versus Fock low-N images | Density Gram and amplitude equal; pair Gram/amplitude differ | Isolated pair action |
| 2899 | Old off-diagonal Ω versus Zhou block-diagonal Ω | Flavor permutation `[2,4,1,3]` gives exact rank0/rank1 Terms equality, N4/N6 | Flavor order not culprit |
| 2900 | Old Fock target projection ladder | `qnd_only`, `PH+`, `PH+Cartan/exchange+`, full `Ry−` Gram all agree for N4/N6 | Discrete projection does not explain low-N difference |
| 2901/2902 | Pair local/cross vacuum images in Zhou/Fock | Individual image norms agree; cross inner product differs by a sign at N4/N6 | Rank-one cross action phase under investigation |
| 2903 | Restore electron mode phase `i^(2m)=(-1)^m` after `m→−m` | Local/cross Gram and calibrated amplitudes match Fock at N4/N6; C2 anchors ≈0 | Source-derived correction accepted for gates |
| 2904/2905/2906 | Repeat all low-N gates on corrected production `ZhouGenerator.jl` | Integral residual ≤1.95e-15, full four-flavor rank-one Terms error ≤5.89e-16, per-part images/amps and C2 match Fock | Passed |
| 2907 | Fresh corrected N10 two-pair pilot | Coefficients, leakage, strictly matched old-window K² agree to ≤1e-14 | Passed, old Job2887 output retained |
| 2908 | Six-pair continuation first try | Existing pair reader wrongly required `:meta` on pair schema | Failed before any new pair output |
| 2909 | Six-pair continuation after reader fix | Exit 0; six pair SHA checkpoints and summary; independent validator passed | Validated L0→L1 slice; see report |
| 2910/2911 | N4/N6 L1→L2 reduced-to-Fock matrix element | CG √(2/3); candidate amplitudes match old Fock to ≤5.3e-16 | Passed |
| 2912 | N4/N6 L1→L0 reduced Hermitian relation | `R_{0←1}=-√3 R_{1←0}*`, max error 1.73e-18 | Passed |
| 2913/2914 | L1→L1 and all `q=-1,0,+1` operator terms | Low-N reduced action Hermitian ≤1.4e-16; four-flavor Terms error ≤5.89e-16 | Passed |
| 2915/2916 | N10 L1→0/1/2 pilot and all six pairs | 18 component SHA checkpoints, independent validator passed | Validated finite saved-window L1 slice; see spin-one report |
| 2917 | N4/N6 L2 partial-bound precursor | `R_{1←2}=-√(5/3)R_{2←1}*` error ≤8.7e-19; L2→L2 Hermitian ≤1.2e-18 | Passed; L3 still absent |
| 2918/2919 | N10 L2→L1/L2 one-pair pilot and all six pairs | Twelve component SHA checkpoints, independent lower-bound validator passed; 110/172 selected-source eigenvalues exceed 0.25 | Partial Loewner lower bound only; L3 pending |
| 2922 | N4/N6 L2→L3 old Fock reference | CG √(3/5) and multiple same-C2 rank-one matrix elements recorded | Zhou cross-basis gate still required |
| 2925 | N4/N6 L2→L3 Zhou/Fock cross-basis gate | Four same-C2 m0 matrix elements match old Fock to ≤4.2e-17 after eigenstate phase | Passed; N10 L3 energy window still pending |
| 2929/2932 | N4/N6 complete all-q Fock versus SO3lver image Gram | Candidate 2×2 Grams agree to 1.73e-18/5.42e-19 | Passed for complete-image upper-bound construction |
| 2934 | N10 `(0,0)` three-target complete-image upper pilot | All Grams/Loewner differences PSD; lower excludes17/27 but upper certifies zero low modes | No-go for six-pair upper; archive pilot only |
| 2936/2937/2938 | N10 certified L3 targets and old-convention lowering KK | 00 pilot, four-pair, final six-pair output; per-row L3 SHA/guard/H/C2, K² PSD, validator 6/6 passed | 22 C2 windows complete, two C2=14 pending frontier recovery |
| 2939 | Only `(1,1),L2` target extension | k48 returned55 states, global frontier23.56243 and H/C2 passed; old k32 source untouched | Used solely for C2=14 target window |
| 2940/2941 | C2=14 recovery first try/retry | 2940 local column-index error, no output; real-input regression passed; 2941 computed two-state `(1,1)` K² | Recovery accepted after independent reapplication |
| 2942 | Final 24-group independent KK validator | Reapplied old-source/new-target operator, both C2=14 frontiers, all other rows unchanged; 6 pairs/24 groups/176 dims/56 low modes | Passed; see final report |

For N4, old pair local/cross vacuum Gram is
`[2.73723965e-6 -2.30982719e-6; -2.30982719e-6 2.75183253e-6]`;
Zhou gives identical diagonal entries and `+2.30982719e-6` off diagonal.
N6 shows the same exact sign inversion (`-2.22711633e-6` old versus
`+2.22711633e-6` Zhou), with matching diagonal entries. The source-derived
`(-1)^m` phase in `ZhouGenerator.jl` fixes both N4/N6 local/cross image
Gram matrices and S→∂S amplitudes, preserving old `m=0` Fock operator
terms. It passed the repeated production gates before Job2907 was submitted.

The rejected Job2887 N10 pilot's strictly matched old four-source/three-target window gave
K² `[0,0,1.54293349e-7,0.008397701]` with old coefficients, versus old
September 5 `[0,0,0.01149077,8.93173845]`. The extra Zhou source at
E=21.986319 and target at E=23.338323 were explicitly excluded from this
comparison. The rejected Job2887 output must not be described as validated
KK physics. The corrected Job2907 on the same strict window gives
`[0,0,0.011490766621175217,8.931738453566814]`; the old values differ
by ≤9.4e-15. Its fitted generator coefficients are
`[-678.848139000925,647.4376803695179]` and vacuum leakage is
`0.000456576384814248`, reproducing the September 5 results.
