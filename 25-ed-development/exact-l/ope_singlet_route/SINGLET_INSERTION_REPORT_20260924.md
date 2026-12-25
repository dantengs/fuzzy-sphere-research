# Zhou N=10 singlet insertion: corrected finite-N diagnostic

## Scope and input identity

This route uses frozen `Zhou_v0.0.3-freeze` commit
`541543104f00677adcaebbd1adfd61806df92130`, its completed N=10
`s0_s0,L=0/2` eigenvectors, and the independently validated
`(sA,sB)=(1/2,1/2),L=0` tensor state. The original 84-edge density atlas,
frozen tag, and all eigenvector checkpoints were read only. Every input
payload and index was checked against its SHA-256 receipt, with H/C₂/norm,
energy, SO(5) Casimir and segment-exchange parity gates on the vacuum, S,
φ₀₀, stress, T_F and T_G states.

The candidate local insertions are `Bρ=ρ†ρ` and `BΔ=Δ†Δ`. Their two-segment
decomposition uses the source-derived KK `ZhouGenerator.jl` monopole
`m→−m,(-1)^m` correction and `ContactCouple/(N√4π)` convention.
`ObsNormRadSq=N=10`; `Γ²=n_A−n_B` fixes the vector phase. The N=10 job
only applied the two candidates at ranks 0 and 2 to saved vectors. It did
not rebuild H or diagonalize any block.

## Small-N operator and state gates

Job 2947 compared the N=4/6 two-segment rank-0 and rank-2 components at
every m against independent four-flavor `GetComponent` Terms **and** their
actions on 12 deterministic half-filled occupation configurations per case.
All 24 checks passed: maximum relative Terms error `4.1054e-16`, action
error `3.7958e-15`.

The first direct Fock state oracle (Job 2956) exposed an invalid test setup:
the one-basis `Operator(be,terms)` constructor defaults to `red_q=1`, while
the individually separated A/B and ordered cross pieces do not preserve all
off-diagonal QNs of `be`. It is retained as a failed diagnostic, not evidence
of a physical discrepancy. With the documented `red_q=0,sym_q=0` Fock path,
Jobs 2957/2960 compared the **same N=4/6 energy, L, C₂ and parity states**,
aligning φ via positive `<φ|Γ²₀|0>` and stress via positive
`<stress|Γ²₂|φ>`. Every local/cross amplitude and each complete Bρ/BΔ
rank-2 amplitude matched the SO3lver reduced action (whose `L=0→2` CG is
one). The maximum complete-operator absolute error was `5.047e-17`.

The historical September N=10 adapter constructs B20 with the one-basis
`Operator(b0,x)` default `red_q=1`. The pinned FuzzifiED
`src/core/operator.jl` documents that this shortcut requires the operator to
fully respect the basis symmetries; the N=4/6 full-candidate checks show it
does not hold here. For example, at N=6 the safe Fock/Zhou Bρ stress
amplitude is `+0.00052810292038633` versus default `−0.00148499423643421`;
BΔ is `−0.00281065796233274` versus default `−0.00306229510693530`.
The largest default-versus-safe discrepancy across six full checks is
`0.0025747763`. This source and low-N action evidence explains why the old
N=10 **rank-2 stress response and derived β** are not an acceptable
calibration reference. It does not use an N=10 fit to invent a correction.

## N=10 raw response and isolation

Job 2949 had a Julia string ParseError before reading inputs or writing
physics; its receipt remains. The fixed runner was fully `Base.include`d in a
fresh Julia process and exercised N=4 candidate construction before Job 2951.
That job ran on example-node-384-3 (32 cores, 128 GiB request), took 91.61 s and
peaked at 8.49 GiB RSS. It atomically saved the following *raw* candidate
matrix elements before any calibration gate:

| Candidate | `<stress|B₂|0>` | `<S_raw|B₀|0>` | `<0|B₀|0>` | `<S|B₀|S>` | `<T_F|B₀|T_F>` | `<T_G|B₀|T_G>` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bρ | −0.00032364851204896047 | −0.000926809266058708 | 0.09086813906804526 | 0.09165648441843022 | 0.09065842176745494 | 0.09065842176745491 |
| BΔ | +0.0014872924525420742 | −0.0009821015853117168 | 0.03204083041132495 | 0.02711963606507536 | 0.02885495066329124 | 0.028854950663291114 |

The raw S responses match the older four-flavor cache to `4e-16` and the
independently normalized single-candidate SSS diagnostics match it to
`3.3e-12`. The T_F/T_G candidate diagonals agree to `1.3e-16`. These are
useful checks on the rank-0 action even though the old rank-2 action failed.

The two response rows have **independent common real phases**. With the
saved Γ²-anchored S state, the raw S row is negative. The calibration
convention multiplies both stress and S rows by `−1` so the first entry of
each is positive, then solves `R_aligned β=(0,1)`:

`R_aligned = [[+0.00032364851204896047, −0.0014872924525420742],
              [+0.000926809266058708, +0.0009821015853117168]]`.

This gives `βρ=876.7902737582256`, `βΔ=190.79762490277463`, normalized
condition `4.950958475658126`, stress-null relative residual below
`2.1e-17`, and unit *aligned* overlap `Z_S_aligned=+1`. With the saved
Γ²-anchored S state the actual signed overlap is `Z_S_raw=−1`.
The Python receipt independently recomputes β, the normalized 2×2 condition,
vacuum subtraction and both signed conventions from the raw CSV.

The vacuum expectation of `O_S=βρBρ+βΔBΔ` is
`85.78561487176532`. Its vacuum-subtracted diagonal matrix elements are
`D_S=−0.24773865736933942`,
`D_TF=−0.7917363785471139`, and
`D_TG=−0.7917363785471707`; T_F/T_G split `5.68e-14`.
These **diagonal differences are not yet signed three-point coefficients**:

| S phase convention | `Z_S` | signed φφS | `D_S/Z_S` | `D_T/Z_S` |
| --- | ---: | ---: | ---: | ---: |
| Saved Γ²-anchored `S_raw` (`<φ|Γ²|S_raw> > 0`) | −1 | +0.19119100418624974 | +0.24773865736933945 | +0.791736378547114 |
| Response-aligned `S′=−S_raw` | +1 | −0.19119100418624974 | −0.24773865736933945 | −0.791736378547114 |

Changing S phase flips the signed three-point values and signed φφS
together. No phase-independent physical sign is claimed here.

The historical default-`red_q=1` N=10 adapter had β
`(1833.6660142061571,−712.2060113573116)` and published centered
SSS/STT values `+4.950466272919158/+1.8844512213315738`. Those use the
different rank-2 stress response and must not be conflated with this corrected
calibration. A subsequent independent matrix-free Q_T route supplied
`n10_tensor_pilot.csv`. The cross audit checked the same integer/half L0
eigenvector SHA, `g=0.9437`, `R²=10`, Γ² `<φ|n|S_raw>`
`+0.04996332752972021` here versus `+0.049963327529720214` there,
and positive T_F/T_G vacuum overlaps tied to `8.47e-15`. Its forward/backward
error is `5.72e-16`; Q_T F/G STT spread is `8.55e-15`.

| Same Γ²-raw S convention | T_F | T_G |
| --- | ---: | ---: |
| O_S signed STT from centered diagonal / `Z_S_raw` | +0.791736378547114 | +0.791736378547171 |
| Q_T signed STT from `<S_raw|Q_T|T>/Z_T` | +0.7776054632690559 | +0.7776054632690473 |

The **observed symmetric relative disagreement is 1.80087153755323%**.
Both values were known before anyone chose a finite-N closeness threshold;
therefore this is an observed diagnostic, **not a preregistered PASS gate**.
The historical Q_T cross number `+0.7776054632690617` is independently
reproduced by the new Q_T route to roundoff. The formal 15% continuum
comparison gate has **not** been tested across N, and the existing N=6–10
data do not establish a stable extrapolation. Neither route supplies a
certified CFT OPE coefficient. The singlet status remains
**`corrected_finite_N_Zhou_proxy_continuum_not_certified`**.

## Receipts, hashes and resource isolation

Remote independent result root:
`/nfs/work/researcher/ZhouSingletOPE_20260924/results`.
Local copies:
`X:/research/fuzzy sphere计算优化/ope_singlet_route/results`.

| File | SHA-256 |
| --- | --- |
| `rank2_gate/rank02_terms_action.csv` | `2b2b875088c8071e0c27b90234199a403bf6f737646e59a7fc5cff02ef00d69f` |
| `rank2_gate/rank2_state_fullcheck.csv` | `0b390c79294cbe92e9dd267be42c28f1eb06367101a3b78e8650012b94187c88` |
| `n10_minimal_v2/raw_candidate_responses.csv` | `245f55585912b2efcf09783ad1aaf3d991bd0e5b56b2e14ec9676ce788c7995e` |
| `n10_minimal_v2/singlet_response.csv` | `8b43c8b8ad4294cde926cbc7c8ac8edf38a6255d53ca454147c351071914e85a` (original `BLOCKED_RAW_ONLY` historical comparison retained) |
| `historical_proxy_estimators.csv` | `20957f7162b116a3a381c84f0b8d18d9113db10b9c00afcdb356effdb9f1d9b2` (read-only September reference) |
| `n10_corrected_final_v2/corrected_finiteN_singlet_proxy.json` | `7d6450eabdc8382f2f89e6197849d97dc69633ebb5ddf32d1e4ae95bd56da962` |
| `n10_stt_cross/n10_tensor_pilot.csv` | `ba87e317d8f5eadc7d70358ab7f6fb50babda74629c03edf1957150a3e3f06b5` (independent Q_T route) |
| `n10_stt_cross/audit_observed_final/n10_stt_cross_channel_audit.json` | `0144bbc76fed7c76a5ff35f77815c821faa0b9d1b633369500019267b8a2e62c` |

`n10_corrected_final_v2/SHA256SUMS` verifies the final local copy. Its JSON
records every input SHA, raw and aligned response, both `Z_S`, both signed
three-point conventions, low-N red-q evidence, independent Python replay and
the unresolved continuum limits. The separate cross audit records the
matched-state/phase/radius evidence, observed 1.8008715% gap and the formal
15% continuum gate as **not tested**. An earlier exploratory cross receipt
used a 2% threshold chosen after seeing the N=10 values; it is preserved but
superseded and must not be read as a preregistered PASS. The final Python
script SHA is
`76709759583b17a99a82ed55fa98325c4e18c48d61c7c3efbabc2d08feb45962`;
the N=10 matrix-free runner SHA is
`59185de774f9f5b323743b416cee5fd34d544249f63a0903e2cbeb22678d0f76`.
The revised independent cross-audit script SHA is
`3eea6a5da90012ea00e85bd8942a0be26f6a14beb7465ca4cebb826917a77585`.

All new cluster jobs used only example-node-384-3 and the independent singlet
directory. Existing 18-block spectra, half-sector checkpoints, 84-edge
density atlas, frozen tag and September external caches were not written.
