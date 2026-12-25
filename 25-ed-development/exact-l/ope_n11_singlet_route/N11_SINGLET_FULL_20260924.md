# Zhou N=11 SSS and STT singlet insertion: finite-size result

## Model, states and source control

The calculation used the frozen Zhou SO(5) DQCP Hamiltonian at
`g*=0.9753477137817606`, N=11, with the completed 18-block 739-state
checkpoint root
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40`.
The original N=10 atlas and the frozen tag remained read only. No H operator
or eigensystem was rebuilt. The singlet insertion candidates are the same
`Bρ=ρ†ρ` and `BΔ=Δ†Δ` two-segment local operators used for N=10, at
`ObsNormRadSq=N=11`, with the source-derived pairing monopole phase and
`ContactCouple/(N√4π)` normalization. The adapter source SHA is
`e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a`.

The N=4/6 four-flavor Terms, occupation-action and actual-state `red_q=0`
gates from the N=10 route were retained. Because N=11 is odd, an additional
N=5 check of both candidates at ranks 0 and 2 tested all twelve `(rank,m,
candidate)` combinations against four-flavor Terms and twelve deterministic
half-filled occupation-state actions each; maximum relative errors were
`4.94e-16` and `1.76e-15` (CSV SHA
`8171daf4362520885cd618701196ce0a712c16c712f9badbc18d348ebcc5f9c2`).

Integer-block source states were selected by the unique `(energy,L,C₂)`
target, not a bare eigenvalue ordinal; checkpoint SHA, exact dimensions,
state norms, H/C₂ residuals and segment-exchange parities were verified:

| Role | `(sA,sB,L,index,E,C₂,P_raw)` |
| --- | --- |
| Vacuum | `(0,0,0,1,13.907015245143073,0,+1)` |
| φ₀₀ | `(0,0,0,2,14.843172891728013,2,−1)` |
| S candidate | `(0,0,0,5,18.404368219571314,0,+1)` |
| Spacetime stress | `(0,0,2,2,18.688167513632916,0,+1)` |
| T_G, internal SO(5) 14 | `(0,0,0,3,16.23878498341567,5,+1)` |
| T_F, same SO(5) 14 | `(1/2,1/2,0,2,16.238784983415687,5,−1 bare segment exchange; +1 four-flavor X)` |

The half-sector T_F came from the independently saved and validated
`/nfs/work/researcher/ZhouOPE_N11_phi_20260924/checkpoints/n11_half_weight11`
segment and L0 eigenvector checkpoints. The original even-N absolute parity
gate was *not* reused: an N=5 same-g four-flavor actual-state/segment
comparison measured vacuum `X_old/P_bare=+1` but φ11, T_F and J11
`X_old/P_bare=−1`, with matching energy and transformation residuals. This
is evidence for these odd-N roles, not a universal full-Hilbert sign rule.
The N=11 half L0 role audit was independently stored with SHA
`11e3c3b29843a64209ae8a89001b90938ae1d4b374154e26e8601d3b5195b546`.
The N=5 extended gate CSV SHA is
`b2d5cd4f28d1597fc26bc35aef2c2924582e1c4c912aefefe3267e7d1ff372a2`.

## Singlet response and SSS finite-N diagnostic

Job 2979 applied each local candidate to the saved vacuum, S and stress
states in `(sA,sB)=(0,0),L=0/2`, first saving the raw matrix elements, then
solving the stress-null/unit-response 2×2 calibration. With Γ² local density
at `R²=11`, the phase anchors are
`<φ|Γ²|0>=+0.25350438455428614` and
`<φ|Γ²|S_raw>=+0.04975970398865101`, hence signed
`φφS_raw=+0.19628735051718732`. This agrees with the independent integer
φφ route.

| Candidate | Raw `<stress|B₂|0>` | Raw `<S_raw|B₀|0>` | `<0|B₀|0>` | `<S|B₀|S>` |
| --- | ---: | ---: | ---: | ---: |
| Bρ | +0.0002925738400314116 | −0.0008433106551211531 | 0.0909201408820266 | 0.09155496332138947 |
| BΔ | −0.0013088424589064757 | −0.0008646256542205671 | 0.03194467409230901 | 0.027666489757804537 |

The calibration aligns the S response row by `−1` without changing the
saved Γ²-anchored S state. It gives `βρ=964.7053844694598`,
`βΔ=215.64670133716785`, normalized condition `4.819177447768201`,
stress-null relative residual `2.60e-17`, rescaling replay error
`1.15e-16`, `Z_S_raw=−1` and `Z_S_aligned=+1`. The vacuum expectation of
`O_S=βρBρ+βΔBΔ` is `94.59991305891025`. The centered S diagonal is
`−0.3101597140128405`.

## T_F/T_G diagonals and signed STT

Job 2997 reused the same β and vacuum subtraction and applied only the
rank-zero candidate operators to the validated T_F and T_G states. The
first attempted launcher, Job 2996, stopped at a local variable shadowing
error before reading large half vectors or writing physics. It and its log
were retained; the corrected source was fully `Base.include`d and its core
CSV/SHA parser dry-run succeeded before Job 2997 wrote a new result root.

| Candidate | `<T_F|B₀|T_F>` | `<T_G|B₀|T_G>` |
| --- | ---: | ---: |
| Bρ | 0.09072596585167955 | 0.09072596585167957 |
| BΔ | 0.029189995796832045 | 0.029189995796832114 |

The vacuum-subtracted O_S tensor diagonals are
`D_TF=−0.7813589849700264` and `D_TG=−0.781358984969998`, a split of
`2.84e-14`. An independent Python replay of both source manifests, β,
vacuum subtraction, F/G symmetry and signed phases found **zero** difference
at the printed precision.

| S phase convention | `Z_S` | signed φφS | signed SSS `D_S/Z_S` | signed STT `D_T/Z_S` |
| --- | ---: | ---: | ---: | ---: |
| Saved Γ²-anchored `S_raw` (`<φ|Γ²|S_raw> > 0`) | −1 | +0.19628735051718732 | +0.3101597140128405 | +0.7813589849700264 |
| Response-aligned `S′=−S_raw` | +1 | −0.19628735051718732 | −0.3101597140128405 | −0.7813589849700264 |

These are **finite-N local-operator proxies**, not certified CFT OPE
coefficients. N=11 has no completed K-primary validation for these states and
no multi-N continuum extrapolation. The sign of an individual three-point
coefficient changes with the S state/operator phase convention; both
conventions and the associated φφS sign are recorded together.

For reference, in the same Γ²-raw S convention the independently computed
N=10 proxies were SSS `+0.24773865736933945` and STT
`+0.791736378547114`. The N=11 values above are `+0.3101597140128405`
and `+0.7813589849700264`. This two-point comparison changes both N and
the tuned coupling (`g=0.9437` versus `g*=0.9753477137817606`), and does
not establish a continuum limit or a 15% extrapolation gate.

## Cost, atomic receipts and hashes

All new physics ran on example-node-384-2, separate from the half-spectrum job
on example-node-384-3:

| Job | Work | Wall time | Peak RSS, GNU time | Slurm sampled peak |
| --- | --- | ---: | ---: | ---: |
| 2975 | Odd-N N=5 Terms/action gate | 7.33 s | 649,988 KiB | — |
| 2979 | Integer S/stress R, β, SSS | 817.64 s | 16,664,256 KiB | about 22,753 MiB |
| 2992/2999 | N=5 four-flavor exchange mapping, with J11 in 2999 | 24.95/22.27 s | 916,524/954,292 KiB | — |
| 2997 | T_F/T_G rank-zero response and STT | 1,090.32 s | 26,496,952 KiB | about 33,043 MiB |

The independent result root is
`/nfs/work/researcher/ZhouSingletOPE_N11_20260924/results`; local copies live at
`X:/research/fuzzy sphere计算优化/ope_n11_singlet_route/results`.

| Artifact | SHA-256 |
| --- | --- |
| N=11 integer L0 eig payload | `137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1` |
| N=11 integer L2 eig payload | `f8f9506b7a5cb7ba5311e3de2412ea68b8254b8e5db328f87c78efd6f3f98294` |
| N=11 half segment payload | `35ad002388c5affa7dbeff436a355f9d81dbe1393c4220a00253976684045d14` |
| N=11 half L0 eig payload | `daa8f4059ea21f1a002666523a331c210ad4184db11f14e33eb8c41ab6a807d6` |
| `n11_core/core_raw_candidate_responses.csv` | `3af7e6e01782dae718a25ec57ef8cfb76a0d291fad5d856ed4b7f268417c0c20` |
| `n11_core/core_singlet_calibration.csv` | `ff66a88fdbb4c345ae7eeb0e7b8b9c452d5cbc93b04e215ae900c630a90ccda4` |
| `n11_core_audit_final/n11_singlet_core_independent_audit.json` | `bcb722b04f07e5071ff6f59c4cb72f0b3f0e1c9001d22ad72f7c30dbbc212732` |
| `n11_tensor/tensor_raw_candidate_diagonals.csv` | `6f06078c18164713ec73f04ff853eabb8d4f413bd31fba718017580df82f93f8` |
| `n11_tensor/tensor_STT_calibration.csv` | `914f022c4965488b9496d3c782b2a09757dc0bf485b6977ce983ca6449cd985c` |
| `n11_tensor_audit_final/n11_singlet_tensor_independent_audit.json` | `75928dfdc361aca8550f24679227907272927b831abb96386f0d03ddc4bfaf77` |

Each core and tensor output directory has create-only raw/calibration files,
`STATUS`, and its own `SHA256SUMS`. The independent audit JSON files have
their own SHA manifests and include all input hashes. The N=11 core runner
SHA is `6b598248f16a0224bd22f5fd5e6c2eaf17973eafc0c2a6564767995636811ae7`;
the final tensor runner SHA is
`7a2d84d9c7c242938502ca708fbd809b529f8e022a1b508b051c556a665456d5`.
The original N=10 singlet results and frozen branch were not modified.
