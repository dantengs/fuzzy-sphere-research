# Local N<=8 fuzzy-sphere results — 2026-09-01

## Scope and safety

All new local calculations obey `N_orb<=8`.  The guarded PowerShell harness
rejects N=9 and N=10 before launching Julia.  The environment is Julia 1.10.12,
FuzzifiED 1.3.0, and FuzzifiED_jll 1.2.4+0 in the workspace-local depot.

## SO(5) DQCP

### Paper-window OPE fit

The missing N=5 point was reconstructed by solving
`Delta_stress(V/U)=3`, giving `V/U=0.86429` and
`Delta_stress=2.999999806`.  The N=5..9 linear 1/N fits are:

| quantity | computed intercept | paper | assessment |
| --- | ---: | ---: | --- |
| `f_phi_phi_S` | 0.2350463 | 0.235(8) | agrees |
| `f_phi_phi_J` | 0.7713061 | 0.771(3) | agrees |
| `f_phi_phi_T` | 1.2418990 | 1.242(7) | agrees |
| stress component | 0.1709161 | Table III prints 0.121(8) | source convention conflict |

The first three reproduce the paper's quoted extrapolations.  The stress result
agrees with `sqrt(2)*0.121=0.171120`, with the approximately 0.171 intercept
visible in Fig. 9c, and with the paper's quoted Ward-identity central charge.
This establishes an internal numerical `sqrt(2)` conflict, not yet a complete
SO(5) Clebsch-Gordan derivation of the conversion.

Using `Delta_phi=0.584`, the literal Table-III number gives `C_T=13.1032`,
whereas `sqrt(2)*0.121` gives `6.5516` and the computed intercept gives
`6.5672`, compared with the paper's `6.561`.

Artifacts:

- `dqcp_analysis/results/so5_dqcp_ope_nm5.csv`
- `dqcp_analysis/results/dqcp_ope_finite_size_fits.csv`
- `dqcp_analysis/results/dqcp_ward_ct_audit.csv`

### Complete local Table-II checks

All 12 Table-II operators were extracted at N=6 and N=8, adding to the existing
12/12 N=7 result.

| N | rows | maximum absolute error from printed three-decimal table | wall time | peak working set |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 12/12 | 4.75802e-4 | 5.088 s | 0.391 GiB |
| 7 | 12/12 | 4.90e-4 | existing run | existing run |
| 8 | 12/12 | 4.97799e-4 | 66.932 s | 1.060 GiB |

The runs use stress-tuned couplings but the conserved current to set the energy
scale, matching Table II.  Stable artifacts are
`results/so5_nm6_spectrum_local.csv`, `results/so5_nm8_spectrum_local.csv`,
`results/table2_comparison_nm6_local.csv`, and
`results/table2_comparison_nm8_local.csv`.

## 3D Ising Table-I OPE matrix elements

All 13 paper estimators now execute at local N=4/6/8.  N=4 lacks the sigma-prime
state, so its four sigma-prime rows are explicitly blank.  The table below lists
the preferred paper estimator; these are raw finite-size values, not the paper's
N>=13 extrapolation.

| # | OPE | N=6 | N=8 | paper extrapolation |
| ---: | --- | ---: | ---: | ---: |
| 1 | `f_sigma_sigma_epsilon` | 0.995500 | 1.011743 | 1.0539(18) |
| 2 | `f_epsilon_epsilon_epsilon` | 2.193698 | 2.010020 | 1.5441(23) |
| 3 | `f_sigma_sigma_epsilon_prime` | 0.006251 | 0.007919 | 0.0529(16) |
| 4 | `f_epsilon_epsilon_epsilon_prime` | 0.690384 | 0.998941 | 1.566(68) |
| 5 | `f_sigma_prime_sigma_epsilon` | 0.005489 | 0.013338 | 0.0515(42) |
| 6 | `f_sigma_prime_sigma_epsilon_prime` | 0.611873 | 0.859310 | 1.294(51) |
| 7 | `f_sigma_prime_epsilon_sigma_prime` | 3.615586 | 3.606772 | 2.98(13) |
| 8 | `f_sigma_sigma_stress` | 0.154879 | 0.202067 | 0.3248(35) |
| 9 | signed `f_sigma_prime_sigma_stress` | -0.052723 | -0.027942 | -0.00007(96) |
| 10 | `f_epsilon_epsilon_stress` via `O_epsilon(l=2)` | 0.653293 | 0.731331 | 0.8951(35) |
| 11 | `f_stress_epsilon_stress` | 0.803892 | 0.908025 | 0.8658(69) |
| 12 | `f_sigma_epsilon_sigma_spin2` | 0.085851 | 0.109467 | 0.400(33) |
| 13 | `f_sigma_epsilon_prime_sigma_spin2` | 0.093533 | 0.285171 | 0.18256(69) |

The low-N behavior of high operators is non-monotonic, so no N<=8 intercept is
claimed as a thermodynamic result.  The paper fitted its largest six sizes,
normally N=13..18 and up to N=48 where DMRG was available.

The local `O_epsilon` construction uses the exact identities

```text
V0 = 4*pi*(2N-1)/N^2 * symmetric(n_up*n_down)
V1 = 4*pi*(2N-3)/N^2 * [symmetric(n_up*n_down)
     + 2/(N-1)*symmetric(n_up*Laplacian(n_down))]
```

At N=4,6,8 its uniform integral matches the original pseudopotential Terms with
relative residual below `5.8e-16`; the transverse-density integral also matches
`GetPolTerms` below `4.5e-16`.  The production `O_epsilon(l=0)` identity check is
below `4.5e-16`.  Scalar and spin-2 forward/backward conjugacy errors are zero.

This validates the paper-selected estimator under the explicit symmetric local
density/Laplacian convention.  It does not prove uniqueness: an integrated-zero
total derivative or improvement term could leave `l=0` unchanged while shifting
`l=2`.  Raw `O_epsilon` modes in the CSV carry a common `sqrt(4*pi)` scaling;
the OPE ratio is unaffected, but unnormalised matrix elements require conversion.

The upstream FuzzifiED example's mixed `f_epsilon_epsilon_epsilon_composite`
column is retained for exact regression but marked invalid for fitting; the
corrected same-operator numerator/denominator is the selected result.

Artifacts:

- `dqcp_analysis/results/ising_table1_ope_n4_n8.csv`
- `dqcp_analysis/results/ising_table1_reproduction_nle8.csv`
- `dqcp_analysis/results/oepsilon_local_decomposition.csv`
- `dqcp_analysis/probe_local_oepsilon.jl`

## Combined atlas and verification

The rebuilt master table contains 972 records: 512 computed SO(5) spectrum
levels, 156 computed OPE rows, the 129 printed Table-VI rows, all 13 published
Ising OPEs, and the bootstrap records.  `low_n_validation.csv` contains 91
rows; all 32 hard numerical checks pass.  The Python suite has 30 passing tests.

- `dqcp_analysis/results/master_operator_table.csv`
- `dqcp_analysis/results/low_n_validation.csv`
- `dqcp_analysis/reference/paper_reproduction_registry.csv`

## Remaining paper coverage

The machine-readable registry records the still-missing DQCP data: Fig. 3 order
parameter scans, all 42 Table-I cells, all 210 Table-V cells, Fig. 7/8 scans and
walking collapse, Fig. 9a-b correlators, and the unfinished nonlocal N=10
Table-VI computation.  Local Table II is complete through the allowed N=8; no
N=9 or N=10 local calculation was run or scheduled.
