# Zhou pinned SO(5) Casimir phase audit

The pinned N=10 example builds its global Casimir with an all-rank
inter-segment density coefficient `-0.5`. For even `N`, `GetDensityMod` uses a
phase convention in which this inter-segment product changes sign. The
coefficient in the same convention is

```julia
-0.5 * (-1)^(N-1)
```

It is `+0.5` for even `N` and the original `-0.5` for odd `N`.
`scripts/so5_c2_density_phase.jl` supplies the minimal coefficient function;
the pinned upstream archive and original example have not been edited.

## Independent original-code failure (N=4)

`scripts/diagnose_original_so5_n4.jl` is a direct transcription of the pinned
example's `cpd_hmt`, `cpd_c2`, `BuildSegOperators`, and `BuildCompOperator`,
without the coupling-scan implementation. cluster-example Slurm job 2841 used 8
physical cores and 16 GiB. In `(sA,sB,L)=(0,0,0)`, dimensions 12,
`||H-H†||/||H||=5.20e-17` and `||C2-C2†||/||C2||=1.66e-16`, yet
`||[H,C2]||/(||H||||C2||)=0.0433166`. The lowest energy is
`4.1765791859805335`; its Casimir expectation is `-4.178240731` and its
relative Casimir eigenstate residual is `0.664049`. The original L=2 block
has no `C2=0` eigenvalue. Full output is in
`results/g_scan_diagnostics/original-c2-2841.out`.

## Single-coefficient correction (N=4)

`scripts/diagnose_c2_density_sign_n4.jl` changes only that density
coefficient from `-0.5` to `+0.5`. Slurm job 2848 found:

| `(sA,sB,L)` | Dimension | Relative `[H,C2]` | Lowest `(E,C2)` | Lowest C2 residual |
|---|---:|---:|---|---:|
| `(0,0,0)` | 12 | `3.316e-16` | `(4.17657918598,0)` | `1.057e-14` |
| `(0,1,1)` | 14 | `1.439e-16` | `(8.95545582208,3)` | `2.156e-15` |
| `(0,0,2)` | 21 | `2.584e-16` | `(9.83263372391,2)` | `5.913e-15` |

The L=2 stress singlet is the **second** energy state,
`E=11.258669497628318`, with `C2≈0` and residual `4.974e-14`. All computed
Casimir eigenvalues are nonnegative to roundoff and follow expected SO(5)
labels (0, 2, 3, 5, 6, 9, 10, 14 in the three blocks). Full output is in
`results/g_scan_diagnostics/c2-sign-2848.out`.

## Four-flavor physical reference

`scripts/diagnose_fock_sp4_n4.jl` independently builds four-flavor
`H=GetDenIntTerms(4,4)-0.9437*GetPairIntTerms(4,4,A)` and the built-in
`GetC2Terms(4,4,:Sp)`, with flavor 2 and 3 exchanged to match
`A=diag([0 1;0 0],[0 1;0 0])`. In the `Ne=8,Lz=0` Fock space of dimension
2194, three random-vector commutator actions give relative errors below
`4.9e-16`. The Fock ground energy is `4.176579185980573` with `C2≈0` and
Casimir residual `1.126e-14`, matching the segmented corrected result.

`scripts/compare_couple_fock_terms_n4.jl` performs a stricter check: each
two-segment scalar channel is expanded through its Clebsch–Gordan sum and
mapped to the same four-flavor Fock basis. On three random complex vectors,
the relative action error versus the independent four-flavor Hamiltonian is
`5.21e-16`; the original segmented Casimir error is `0.61–0.64`; the
single-coefficient corrected Casimir error is `1.26–1.31e-15`. This verifies
the operator identity on the whole fixed `Ne,Lz` Fock space, rather than
only comparing a few low energies. Slurm jobs 2846 and 2849 produced the
saved logs in `results/g_scan_diagnostics/`.

## Parity and larger small-size checks

`scripts/validate_so5_c2_phase.jl` ran in jobs 2851 (N=3), 2852 (N=5), and
2853 (N=6), each capped at 8 physical cores and 16 GiB. The three
representative blocks were `(0,0,L0)`, `(0,1,L1)`, and `(0,0,L2)`.

- At odd N=3 and N=5, the original and phase-rule C2 actions agree on a
  random vector within about `2.3e-16`. Original `[H,C2]` random-vector
  action errors are below `8e-16`, and the lowest C2 eigenvalues are
  nonnegative to about `1.3e-14`.
- At even N=6, original `[H,C2]` action errors are `0.0538079`, `0.0244894`,
  and `0.0305074` in the three blocks; the corrected errors are `7.972e-16`,
  `6.775e-16`, and `8.590e-16`. The lowest C2 eigenvalues are at least
  `-2.04e-14` (roundoff), and the measured low-energy labels follow the
  expected SO(5) values.

The machine-readable records and full logs are in
`results/g_scan_diagnostics/parity-n{3,5,6}-*.toml` and corresponding
`parity-*.out` files. These small-size results support the parity rule; an
independent N=10 spot check is still required before production use. No N=10
job was submitted from this branch.
