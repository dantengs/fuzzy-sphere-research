# N=10 SO(5) KK analysis across the frozen L≤2 blocks

The source spectrum is the frozen `Zhou_v0.0.3-freeze` commit `5415431`:
18 SO3lver subgroup blocks, 610 saved eigenstates, `g=0.9437`. Every
original source eigenvector remains unchanged. The analysis uses the same
September 5 two-candidate local generator, normalized by the singlet
calibration, with coefficients
`[-678.848139000925,647.4376803695179]`.
The old four-source/three-target singlet K² spectrum is reproduced to
`9.4e-15` (see `REPORT_20260924.md`).

The rank-one generator now has every angular target needed by the **saved
L≤2 sources**:

| Source | Target angular momenta | Spatial weights | Saved source states |
| --- | --- | --- | ---: |
| L0 | L1 | 3 | 205 |
| L1 | L0, L1, L2 | 1/3, 1, 5/3 | 207 |
| L2 | L1, L2, L3 | 3/5, 1, 7/5 | 198 |

The L3 targets required six additional blocks. They were selected by a
separate, SHA-bound low-energy spectrum index: `(0,0),(0,2),(1,1)` from
`nev=32`; `(0,1),(1,2),(2,2)` from `nev=48`. The L3 segment-space payload
is byte-identical to the frozen source basis (SHA-256
`fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87`).
All 22 originally comparable `(pair,C2)` L2 source windows have L3 target
energy guards and H/C2 residual gates. The backend constructs the local
generator matrix-free across L2→L3, retains only
`E_target < E_source−1e−10`, and adds its positive semidefinite
`(7/5)K₃†K₃` term to the validated L1/L2 lowering contributions.
The old partial six-pair result is preserved separately.

The two remaining `(0,0)` and `(1,1)` `C2=14` windows were closed using
the pinned SO3lver solver's **global** lowest-eigenvalue request
`eigsolve(..., :SR)` rather than requiring a higher state of the same C2.
For both frozen L2 sources, `E=[22.4734831467,22.7432080568]`.
The relevant frontiers are:

| Pair | Frozen L1 global frontier | L2 target global frontier | L3 global frontier |
| --- | ---: | ---: | ---: |
| `(0,0)` | 23.9272007033 | 22.8129197625, frozen | 23.2650807849 |
| `(1,1)` | 23.1972251401 | 23.5624296160, extended target | 23.3025821147 |

Every frontier strictly exceeds the largest source energy and has a
positive final internal gap; all source/target H and C2 residuals pass.
Neither L3 target list contains a C2=14 state below the source energies.
Thus the L3 **lowering** contribution for these two windows is a
*certified zero*, rather than a missing value. Only the `(1,1),L2`
**target** was extended to `nev=48` (55 returned states), using an
independent selection index and the same segment isometry. Both L2
**source** vectors remain the original k32 states. The old/new target
common-window `K†K` difference is `2.28e-24`.

The recovered two-state K² eigenvalues are
`[≈0,15.434935445187786]` for `(0,0)` and
`[≈0,15.434935445182465]` for `(1,1)`. Their agreement to
`5.3e-12` also checks the SO(5)-related subgroup components.

## Acceptance and interpretation

The six-pair L2→L3 energy-filtered run, Job2938, saved one immutable
checkpoint per pair plus a six-pair summary. The independent validator
rehashed every selected external L3 eigensystem, result, and segment
payload; checked model/package/runner identity, H/C2 residuals, each
same-C2 target guard, strict lowering selection, image-Gram positivity,
and the K² increment. It passed 6/6 pairs. Jobs2940/2941 then addressed
the targeted `C2=14` gap: 2940 stopped before output due to a local-column
index bug; a read-only regression on source IDs `[26,32]` and the new
target passed, and 2941 completed. No old payload was overwritten.

The final `results/n10_spin2_complete/summary.ckpt` merges the unchanged
22-group result with the two separate recovery checkpoints. Independent
Job2942 re-applied the rank-one operator from the frozen `(1,1),L2`
source into the extended L2 target, reconstructed both C2=14 matrices,
verified their positive eigenvalues and the two global-frontier proofs,
and confirmed every other C2 row was unchanged. It passed **six pairs,
24 comparable C2 groups, 176 saved-source dimensions**, with **56
finite-window K² eigenvalues ≤0.25**. Those 56 modes are *not* declared
conformal primaries: the source basis is a low-energy subset, the historical
threshold is a numerical criterion, and C2 alone may alias high SO(5)
representations. Saved target-image leakage and energy ceilings remain in
the per-channel artifacts. States outside certified windows are not filled
with zero.

Job2938: 2:19.87 wall, peak RSS 10,023,644 KiB, exit 0.
Job2941: 1:15.64 wall, peak RSS 9,072,016 KiB, exit 0.
Independent Job2942: 1:18.11 wall, peak RSS 9,344,952 KiB, exit 0.
All ran on isolated `example-node-384-2`; the L3 spectrum was produced
independently on another node.

## Reproducible artifacts

- Final 24-group summary:
  `results/n10_spin2_complete/summary.ckpt/payload.jls`, SHA-256
  `5f391418270627289a0a37c65f2b8f86e2fc73e617e39d2c499f117cc9f899ce`.
- Separate C2=14 recovery pair payload SHAs:
  `(0,0)` `ed73cd5516030d15bc4ed715eac33cbc50d54b62d3ca8b4afed18867faf10dfc`;
  `(1,1)` `105cdaacbff9e7fab7843c99a51a5f9ab311105e9df5bb31f351a54028500fe7`.
- L3 six-pair selection TSV SHA-256
  `75d1cf935c230b952b6661e37692cffe8e0fe1e6ff78a3c8953d299bd2f6fe42`;
  extended L2 target selection TSV SHA-256
  `9bd7305cbb369d1c50cc38953761cccd56f7cfe776ea1854afb174b3364289db`.
- Prior L0 and L1 reports, candidate action tests, partial lower-bound
  report, and the deliberately stopped complete-image upper-bound pilot
  remain archived separately. The upper-bound pilot did not certify low
  modes and was not scaled beyond `(0,0)`.

The final output is a **complete rank-one angular-component and certified
energy-window analysis for the selected saved N10 source subspaces**. It
does not claim the unsaved higher-energy eigenstates or all possible SO(5)
irreps have been enumerated.
