# SO(5) DQCP spectrum/OPE continuation checkpoint

Date: 2026-09-02  
Model boundary: four fermion flavours, half filling, `Sp(2) ~= Spin(5)`. No six-flavour O(5)-vector coefficient is imported.

## Executive status

This continuation closes the local, reproducible part of the calculation but does not claim values that the available data cannot determine.

- The DQCP-specific non-scalar `K^dagger K` construction is implemented and evaluated on all 171 queued N=6--8 levels in 105 exact-symmetry channels.
- The SO(5) representation parser was corrected: six N=7 `C2=10` placeholder rows are now representation `81`; the atlas and 972-row master table rebuild deterministically.
- The existing projected OPE sequence for the lowest `S`, `J`, `T`, and stress operators is preserved. The second scalar in representation `14` remains a finite-size `T'` candidate, not an exact CFT-primary identification.
- `TTT/VVT` is computed at N=5--8 in trace and isometric Clebsch conventions, but remains provisional because the local Lambda=19 artifact does not preserve its Clebsch convention and a controlled continuum extrapolation is unavailable.
- `STT/VVT` and `SSS/VVT` are not determined. The attempted current-orthogonalization measures combinations contaminated by the allowed `SJJ` coefficient; those numbers are retained only as diagnostics and excluded from bootstrap comparison.
- The N=10 remote spectrum and blocked-OPE jobs cannot be resumed because no configured reachable host both has Slurm and mounts the original project tree.

## Spectrum and primary-projection result

For non-scalar sources, the implemented Wigner--Eckart weights are

```text
w(l,l+1) = (2l+3)/(l+1),
w(l,l-1) = (2l-1)/l.
```

All 171 queued levels are reachable and all source/target windows are cutoff closed. The smallest closure margin is 1.088. Maximum residuals are `9.16e-10` for `H`, `5.23e-8` for `L^2`, and `6.19e-9` for `C2`; the constructed `K^2` Hermiticity error is zero. The 48/72-state cutoff comparison is stable for 169/171 levels.

| finite-size K-subspace evidence | count |
|---|---:|
| primary-subspace supported | 49 |
| descendant-dominated | 104 |
| mixed/threshold-indeterminate | 16 |
| cutoff-sensitive indeterminate | 2 |

These are evidence labels at finite size, not exact CFT primary labels.

The projected second scalar in representation `14` has

| N | Delta(T' candidate) | f(phi phi T' candidate) |
|---:|---:|---:|
| 5 | 4.508122198 | 0.031423837 |
| 6 | 4.449729870 | 0.039975099 |
| 7 | 4.409099877 | 0.046658347 |
| 8 | 4.381461452 | 0.052041259 |

The simple `1/N` intercepts, `Delta ~= 4.168056` and `f ~= 0.086004`, are trend diagnostics only and are not promoted.

## OPE status

The already validated same-size projected coefficients are

| N | f(phi phi S) | f(phi phi J) | f(phi phi T) | f(phi phi stress) |
|---:|---:|---:|---:|---:|
| 5 | 0.144803771 | 0.741858645 | 1.132324816 | 0.080367148 |
| 6 | 0.158967003 | 0.746717851 | 1.151504391 | 0.094545063 |
| 7 | 0.169681063 | 0.749990644 | 1.164471367 | 0.105327978 |
| 8 | 0.178218007 | 0.752681559 | 1.173775895 | 0.113898125 |

For the new tensor self-coupling, with

```text
q_ABC = tr(E^A E^B E^C),
D_ABC = sqrt(20/27) q_ABC,
```

the finite-size results are

| N | TTT/VVT, trace convention | TTT/VVT, isometric convention |
|---:|---:|---:|
| 5 | 2.823540961 | 3.280658136 |
| 6 | 2.603605566 | 3.025116299 |
| 7 | 2.459057225 | 2.857166304 |
| 8 | 2.358168010 | 2.739943629 |

Both component realizations satisfy the expected exact factor-two relation; the worst Wigner--Eckart relative error is `9.13e-14`. Fits of the form `a+b/N` give rejected intercept windows `1.574--1.652` (trace) and `1.829--1.919` (isometric). Neither is a final continuum coefficient.

For a microscopic singlet probe `Q=a S+b H+...`, fixing its diagonal current matrix element to the vacuum value produces

```text
chi_X = lambda_SXX - (Delta_X/Delta_J) lambda_SJJ + higher-mixing terms,
```

not `lambda_SXX`. Therefore the previously generated N=5--8 sequences `1.398497, 1.157005, 1.010861, 0.914326` and `0.517042, 0.497399, 0.481123, 0.470289` are respectively `chi_T/f_VVT` and `chi_S/f_VVT` diagnostics. They are not STT/SSS estimates or bounds. A synthetic nonzero-`lambda_SJJ` regression test enforces this distinction.

## Exact external blockers

1. N=10: `node0`, `node1`, and `node2` time out. The reachable aliases do not mount `/scratch/ed/fuzzy_sphere_so5_dqcp_20260830`; only IHEP has Slurm, but it lacks that project tree. Resume requires restored access followed by the documented hash-first recovery sequence.
2. TTT: recover the original Lambda=19 crossing/CG convention, then add enough sizes/tuning variations to control finite-size corrections.
3. STT/SSS: enlarge the independent singlet operator basis and solve the `H/S/higher-singlet` mixing problem while retaining a nonzero `lambda_SJJ`; current orthogonalization alone is insufficient.

## Validation record

- Python analysis suite: 37/37 passed.
- Remaining-OPE exact Clebsch tests: 13/13 passed.
- Synthetic current-orthogonalization bias tests: 5/5 passed.
- Remaining-OPE artifact tests: 111/111 passed.
- K-projection worker validation: 17 baseline tests, 7 new Julia tests, 23 projected-OPE regressions, and one 171-row queue-coverage test passed.

Primary artifacts:

- `dqcp_k_projection/DQCP_K_DERIVATION_AUDIT_20260902.md`
- `dqcp_k_projection/results/dqcp_k_retest_queue_classified_n6_n8.csv`
- `dqcp_analysis/results/so5_remaining_ope_task_d/finite_size_summary.csv`
- `docs/so5_remaining_ope_task_d_20260902.md`
- `docs/n10_spectrum_continuation_20260901.md`
- `docs/n10_ope_continuation_20260901.md`
