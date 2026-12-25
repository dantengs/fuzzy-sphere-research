# Task D: remaining SO(5) DQCP OPE targets

Date: 2026-09-02  
Model boundary: four fermion flavours, half filling, `Sp(2) ~= Spin(5)` only.  
Status: TTT derivation and low-size computation conditionally pass; STT and SSS are not determined. The registry status records these blockers.

## Outcome

The microscopic TTT estimator passes exact SO(5) and numerical consistency
tests at `N_orb = 5, 6, 7, 8`. It drifts appreciably with size, and the local
Lambda=19 artifacts do not state which normalization of the unique
`14 x 14 x 14` invariant is used. TTT is therefore reported in both trace and
isometric Clebsch conventions and remains provisional.

The attempted S-probe prescription does **not** determine STT or SSS. It makes
the probe diagonal matrix element in the current state equal to the vacuum
value, but the allowed `SJJ` coefficient is generically nonzero. The resulting
numbers are current-orthogonalized diagonal combinations, not bootstrap OPE
coefficients. They have been relabeled throughout the code and artifacts,
removed from bootstrap comparisons, and the registry marks both targets
blocked.

Raw atlas edges are not read by the implementation and are not interpreted as
OPE coefficients.

## CFT and phase convention ledger

The local paper defines unit two-point functions and OPE coefficients in
`paper_reader/source/paper_round_1_0929_clean.tex:533`-`549`, the normalized
state/operator map in lines `564`-`581`, the SO(5) polarizations in lines
`811`-`842`, and the measured components in lines `850`-`879`. In particular,
the paper's `f_phi_phi_T` is already a unit-two-point coefficient and its
component formula contains the factor `sqrt(2)`.

- Every eigenstate used below is normalized to one by the eigensolver.
- The vacuum phase is the eigensolver phase. The zero-weight vector state is
  rephased so `<phi_00|n_2|0> > 0`; this is the microscopic vector-field
  normalization.
- The singlet is rephased so `<phi_00|n_2|S> > 0`, hence `lambda_VVS > 0`.
- The charged vector and tensor states are rephased so the paper component of
  `lambda_VVT` is positive.
- The zero-weight tensor state is then tied to the charged tensor state by
  equality of the normalized `F` and `G` vacuum overlaps. This prevents an
  independent, unphysical sign choice between two weights of the same SO(5)
  multiplet.
- `ObsNormRadSq = N_orb` and the common spherical-harmonic/radial factor cancels
  between each diagonal matrix element and the corresponding vacuum-to-primary
  matrix element. All final targets are divided by the same-size paper
  coefficient `f_VVT`.
- Singlet diagonal matrix elements are vacuum-subtracted. The raw Hamiltonian
  density is unusable as a singlet interpolating field because
  `<S|H|0> = E_0 <S|0> = 0`.

The stress-tensor `sqrt(2)` ambiguity elsewhere in the repository is unrelated
to the lowercase SO(5) tensor `T` studied here.

## SO(5) Clebsch derivation

Let `E^A` be an orthonormal basis of real symmetric traceless `5 x 5` matrices,
`tr(E^A E^B) = delta^{AB}`. The STT projector is

```text
P_ij,kl = (delta_ik delta_jl + delta_il delta_jk)/2
          - delta_ij delta_kl/5,
P_ij,ij = 14.
```

The unit VVT Clebsch is `C^A_ij = E^A_ij`. Choose

```text
v+ = (e4 - i e3)/sqrt(2),
F  = (e2 v+^T + v+ e2^T)/sqrt(2),
G  = diag(-1,4,-1,-1,-1)/sqrt(20).
```

Then `tr(F^dagger F) = tr(G^2) = 1` and

```text
v+^dagger F e2 = 1/sqrt(2),
tr(F^dagger G F) = 3/(2 sqrt(20)),
tr(G^3) = 3/sqrt(20).
```

The last two components have the exact ratio two. For the trace invariant

```text
q_ABC = tr(E^A E^B E^C),
sum_AB q_ABC q_ABD = (27/20) delta_CD.
```

Thus the isometric invariant is
`D_ABC = sqrt(20/27) q_ABC`. The component estimators are

```text
lambda_TTT(trace)
  = <T_F|Q_G|T_F> /
    (<T_G|Q_G|0> * 3/(2 sqrt(20)))
  = <T_G|Q_G|T_G> /
    (<T_G|Q_G|0> * 3/sqrt(20)),

lambda_TTT(isometric)
  = lambda_TTT(trace) / sqrt(20/27).
```

The equality of the two lines is an independent component/Wigner-Eckart test,
not an imposed average.

## Failed singlet-isolation attempt and exact bias

The microscopic singlet probes are the scalar components of density squared,
symplectic-pair squared, and the locally fitted DQCP generator. The tested
prescription orthogonalizes each `Q` against the Hamiltonian direction by using
the conserved-current state `|J>`:

```text
beta_Q = (<J|Q|J> - <0|Q|0>) / (<J|H|J> - <0|H|0>),
Q_perp = Q - beta_Q H.
```

This does not isolate `S`. If `Q = a S + b H + ...`, then for `X=S,T`

```text
chi_X = (<X|Q_perp|X> - <0|Q_perp|0>) / <S|Q_perp|0>
      = lambda_SXX - (Delta_X/Delta_J) lambda_SJJ + higher-mixing terms.
```

Since `lambda_SJJ` is allowed and was not measured, `chi_S` and `chi_T` cannot
be converted to `lambda_SSS` and `lambda_STT`. The three orthogonalized probes
agree numerically because, without the optional gradient probe, they span
essentially one non-Hamiltonian direction plus `H`; this agreement is algebraic,
not a mixing-isolation check. A synthetic nonzero-`lambda_SJJ` regression test
now verifies the bias formula and rejects the old interpretation.

## Finite-size results

All signs below follow the phase convention above.

| `N_orb` | `f_VVT` | TTT/VVT trace | TTT/VVT isometric | diagnostic `chi_T/f_VVT` | diagnostic `chi_S/f_VVT` |
|---:|---:|---:|---:|---:|---:|
| 5 | 1.132325 | 2.823541 | 3.280658 | 1.398497 | 0.517042 |
| 6 | 1.151504 | 2.603606 | 3.025116 | 1.157005 | 0.497399 |
| 7 | 1.164471 | 2.459057 | 2.857166 | 1.010861 | 0.481123 |
| 8 | 1.173776 | 2.358168 | 2.739944 | 0.914326 | 0.470289 |

The first two numerical columns are controlled finite-size TTT measurements,
not continuum bounds. Their observed `N=5`-`8` envelopes are `[2.358,2.824]`
(trace) and `[2.740,3.281]` (isometric). The final two columns are retained only
as reproducibility diagnostics; they are not STT/SSS estimates or bounds.

For diagnosis only, fits to `a+b/N` over windows `N=5`-`8`, `6`-`8`, and
`7`-`8` give intercept ranges

| quantity | rejected `1/N` intercept range |
|---|---:|
| TTT/VVT trace | 1.574-1.652 |
| TTT/VVT isometric | 1.829-1.919 |

The TTT correction exponent was not fitted and pseudo-critical drift is
expected, so both TTT fits remain rejected. No extrapolation or bootstrap
comparison is performed for `chi_S` or `chi_T`. No finite-size result here
establishes a bootstrap/fuzzy contradiction.

The registry's Lambda=19 TTT value is not inserted into the fit artifact or
compared with either line because its trace-versus-isometric CG provenance is
missing.

## Validation

Worst residual over `N_orb=5`-`8`:

| gate | worst residual | threshold |
|---|---:|---:|
| current-orthogonality diagnostic | `7.78e-12` | `1e-8` |
| current-orthogonalized probe agreement | `1.23e-9` | `1e-8` |
| forward/backward Hermiticity | `3.73e-13` | `1e-8` |
| TTT zero/weight Wigner-Eckart equality | `9.13e-14` | `1e-8` |
| normalized F/G tensor phase tie | `2.56e-13` | `1e-8` |
| traceless-tensor vacuum component | `1.33e-16` | `1e-8` |

The exact tests pass 13 SO(5) Clebsch assertions and 5 synthetic
nonzero-`lambda_SJJ` bias assertions. The estimator constructs the
cross-Cartan tensor maps with `red_q=0` and checks their forward/backward
conjugacy at run time. The finite-size artifact test has 111 passing assertions,
including model identity, positive `f_VVT`, raw-H exclusion, probe agreement,
both tensor components, Hermiticity, K-projection acceptance, and absence of
atlas fields.

Reproduction commands on Windows:

```powershell
$env:JULIA_DEPOT_PATH=(Resolve-Path '.julia-depot').Path
& '.\.runtime\julia-1.10.12\bin\julia.exe' --startup-file=no --compiled-modules=no `
  '.\dqcp_reproduction\dqcp_analysis\test_so5_remaining_ope_cg.jl'
& '.\.runtime\julia-1.10.12\bin\julia.exe' --startup-file=no --compiled-modules=no `
  '.\dqcp_reproduction\dqcp_analysis\test_so5_remaining_ope_results.jl'
```

## Exact blockers to target promotion

1. The Lambda=19 vector/CG source is not preserved in local artifacts, so its
   `lambda_TTT` cannot yet be identified with either `q_ABC` or the isometric
   `D_ABC` convention.
2. The current-orthogonalized S probe measures
   `lambda_SXX-(Delta_X/Delta_J)lambda_SJJ`, not `lambda_SXX`; STT and SSS are
   therefore not determined at any of the reported sizes.
3. The microscopic `S` and `T` representatives are selected by the present
   low-lying K-projected subspace. Higher primary/descendant mixing has not been
   closed with derivative probes and an enlarged variational basis.
4. Only four registered DQCP tunings were computed. A controlled finite-size
   ansatz, pseudo-critical drift model, and tuning sensitivity are absent.
5. The current three singlet probes are not three independent CFT directions
   after quotienting by `H`; their small spread must not be used as the full
   mixing uncertainty.
6. State vectors are regenerated in memory rather than persisted, so phase and
   component checks are reproducible only by rerunning the estimator.

No `one_max` escalation is warranted: there is no sharply defined contradiction
after the independent SO(5) derivation; the remaining problems are missing
provenance and missing operator-basis data.

## Independent verdict

The final independent xhigh review is **conditional pass for TTT and fail for
the task as a three-target determination**. It reproduced the values in a
tighter `N=5` run within `3.7e-13`, confirmed the SO(5) algebra and absence of
atlas input, and identified the nonzero-`lambda_SJJ` bias above. This report,
the artifact schema, tests, and registry statuses incorporate that verdict.

## Files

- `dqcp_analysis/so5_remaining_ope_cg.jl`: exact SO(5) projector and Clebsches.
- `dqcp_analysis/so5_dqcp_remaining_ope.jl`: finite-size estimator and gates.
- `dqcp_analysis/test_so5_remaining_ope_cg.jl`: exact algebra tests.
- `dqcp_analysis/test_so5_remaining_ope_results.jl`: artifact-level numerical tests.
- `dqcp_analysis/summarize_so5_remaining_ope.jl`: deterministic summary/fit diagnostics.
- `dqcp_analysis/relabel_so5_remaining_ope_artifacts.jl`: audited schema correction for the S diagnostics.
- `dqcp_analysis/results/so5_remaining_ope_task_d/`: `N=5`-`8` rows and aggregate CSV files.
