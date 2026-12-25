# Independent Job 3043 audit and export

Executed 2026-10-10. No jobs submitted, and no remote files written or changed.

`results_final/audit.json` records `numerical_pass_finite_window`. This means successful replay of saved finite-window KK numerics, subject to the original Job 2946 eigensolver audit. It does not certify conformal primaries or complete Hilbert-space coverage.

## Inputs and evidence

- Frozen N = 11, g = 0.9753477137817606; all six subgroup pairs and L = 0, 1, 2; 739 original states.
- Job 2946 spectrum run payload SHA: `3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2`.
- Frozen segment/basis payload SHA: `1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5`.
- All 64 payloads hashed on the remote server: 18 eigensystems, 18 diagnostic blocks, 24 KK edges, two KK summaries, run, and segment spaces. Original eigenvectors are hashed as streams and not deserialized.
- Four frozen backend source files, two actual package source files and the original spectrum TSV match the historical SHA pins. Full package/source identities from run metadata are preserved, without claiming a new full-package audit.
- Scalar/spin-one outputs are the completed historical Job 3043 results. `job3043_export.json` is a 2.3 MB standard-library JSON export of the small matrices, summaries and original diagnostic rows.

## Checks performed

Exact six-pair/angular/schema/model coverage; SHA binding; full indexed energy/C2 correspondence; original diagnostic H/C2 residuals and norms; finite matrix dimensions; symmetric positive semidefinite candidate Gram; candidate and calibrated-image capture bounds; shared scalar calibration; N11 vacuum/S-to-derivative fit and phase; L1-to-L0 = -sqrt(3) times the adjoint L0-to-L1; L1 self Hermiticity; weights 3 for L0, and 1/3, 1, 5/3 for L1; same-C2 strictly descending energy mask; historical K2 eigenvalues/matrix; low-space Q projector; projected-H diagonalization and mixing residuals; original source indices and target closure margins.

N4 and N6 tests reconstruct K2 from independent previously exported candidate matrices, compare saved K2/Q projectors and mixed energies, and exercise the new Gram checks. Twelve N4 and fourteen N6 actual channels pass, including the L2-to-L1/L2/L3 K2 reconstruction with weights 3/5, 1, 7/5. Fourteen deliberate corruptions of actual N11 data are rejected: missing edge, wrong eig SHA, coupling, Gram, conjugacy, weight, calibration index, Q, K2, source index, source pin, frozen run SHA, basis SHA and checkpoint digest map. See `test_results.json` for fixture hashes and rejection reasons.

## Data contract

All source indices and mode numbers are one-based. `pair` is `s0_s0`, etc. State identity includes run payload SHA, N, full-precision g, subgroup pair, L, eig payload SHA and original index.

| File | Contents |
|---|---|
| `original_states.csv` | All 739 saved states, immutable identity, energies/C2, diagnostic residuals/norm |
| `frontier.csv` | Full block dimension/count, global ceiling/terminal gap, each C2 count and ceiling |
| `projected_states.csv` | 317 modes across thresholds 0.05, 0.1, 0.25, 0.5, energy/Delta, H mixing residual and K2 expectation |
| `projection_coefficients.csv` | Complete dense Q coordinates linked to original state identities |
| `projections.json` | Dense row-major Q, original source indices, K2, its full spectrum, threshold, closure |
| `generator_links.csv` | All signed reduced generator entries in all 24 edges, source/target SHA/index, CG weight, same-C2 and lowering flags |
| `channel_coverage.csv` | Explicit missing-target, empty-closure, excluded source and finite-window image-norm data |
| `calibration.json` | Coefficients, alpha, current/vacuum scales, S/derivative indices, phase and fit diagnostics |
| `audit.json` | Verification status, all input/output hashes, source identities and limitations |

At threshold 0.25, Q retains the historical phase/gauge after independent projector and projected-H checks. Other thresholds use a reproducible largest-component-positive phase; OPE phase conventions must still be fixed physically. Mixed-state OPE is Q_bra† M Q_ket; assigning a mode to its largest old-index component is not a valid replacement.

`K2_expectation` is the expectation in an energy-diagonalized low-K2 vector. Individual low-K2 eigenvalues in `projections.json` generally do not correspond one-to-one to these energy modes. The full spectral subspace and mixed-Q representations are both preserved.

`channel_coverage.csv` uses the historical per-C2 ceilings to reproduce historical Q. This is not a new completeness proof. Missing C2 targets remain missing and are never fabricated as zero. Source L2 has no historical generator measurements. Original payload norms and residuals are rechecked from diagnostics; orthogonality, fresh H actions and eigensolver coverage were not remeasured here. Captured and missing image norms apply to original individual source columns only: the saved diagonal-source Gram does not provide cross-source terms needed for exact mixed-Q image leakage.

At threshold 0.25, the s0_s0 scalar singlet modes have Delta = 0, 2.8219284861, 5.3211886606 and 5.8883119567. The last has H mixing residual 0.00127847866 and K2 expectation 0.00911934021. These must not be named S′/S″ from energy order alone; operator overlap and descendant evidence are additional inputs.

## Reproduction

From PowerShell, use an unused output path; export only reads the remote server:

```powershell
& './n11_complete_20261010/audit/run_export.ps1' -OutputPath './n11_complete_20261010/audit/job3043_export_replay.json'
python './n11_complete_20261010/audit/audit_v1.py' './n11_complete_20261010/audit/job3043_export_replay.json' './n11_complete_20261010/audit/results_replay'
python './n11_complete_20261010/audit/test_audit.py'
```

No Julia package is required by the exporter: Serialization, SHA and basic Julia suffice, because this export never deserializes package-defined segment spaces. It reads small diagnostic and overlap payloads and streams large files only for SHA. Run it on a cluster host where read-only sequential hashing is allowed. The NumPy replay is local and uses no production backend code.

## New L0/L1/L2 production adapter

`export_new_kk.jl` and `audit_new.py` are separate adapters for the new seven-edge-per-pair production format. They do not alter the historical audit. The new exporter must run on an allocated compute node: each new target checkpoint contains vectors, and the exporter loads one target at a time, discards its vectors and exports only the small metadata/matrices. Its optional final argument selects smoke pairs, e.g. `0:0`; the full production audit requires all six pairs and all 739 original sources.

```bash
julia --startup-file=no --threads=1 audit/export_new_kk.jl production/profile.toml audit/new_kk_export.json
python3 audit/audit_new.py audit/new_kk_export.json audit/new_results --profile production/profile.toml --code production/code --legacy audit/results_final
```

For actual N4/N6 production-format smoke data, pass the smoke profile to both commands, add `0:0` to the exporter and `--smoke` to the Python command. Smoke receipts have status `smoke_numerical_pass` and cannot be used as N11 OPE authorization. `N11_AUDIT_CODE_ROOT` can override the exporter’s default `../production/code` location.

The new audit requires the exact production profile and complete source-tree hashes, source/run/basis identity, all original source-state rows, compatibility witnesses, target residual/orthogonality evidence, complete global target guard, independent repeated-solve evidence for fresh targets, calibrated coefficients, source-target candidate capture bounds, C2 selection, all K2 matrices/eigenvalues, low-space projectors, mixed energies and H residuals. L2 angular weights are 3/5, 1, 7/5. Empty C2 target channels may contribute zero only after the complete unfiltered global target frontier guards the source energy.

Raw `generator_links.csv` points into new target checkpoint gauges and indices. `target_basis_maps.csv` holds B = V_target† V_original, with target rows and original columns. L1/L2 maps are measured by production; L0 uses the identity only when the target carries the exact inherited original eig SHA, matching dimension and indexed energies. The audit checks B†B, energy/C2 intertwining and Hermiticity in the original source gauge. It checks the signed L2/L1 conjugacy using B1†M21 and B2†M12, and L1/L0 conjugacy when the identity map is proved.

`generator_links_old_basis.csv` contains B†M with original target payload identities. `generator_subspace_norms.csv` and `edge_metrics.csv` preserve original-column full image norms, captured new-target norms and old-target-subspace remainder. L3 has no original target catalogue; its new-target capture lies outside that catalogue and must not be called a leakage defect. These norms are per original source column and cannot determine coherent mixed-Q leakage without cross-source Gram data.

The complete new export receipt uses schema `n11-complete-kk-export-v1` and hashes every exported table. It preserves the original-state Q format needed for frozen-atlas OPE contraction. New target identities remain separate from the 739 original states.

Actual production-format smoke export replay succeeded for N4 (34 original states, seven edges, 54 projected modes) and N6 (74 original states, seven edges, 87 projected modes). See `new_smoke_N4_final/audit.json` and `../receipts/integration_3263/N6_audit/audit.json`. Fourteen deliberate mutations are rejected for each actual export; receipts are `test_new_N4_results.json` and `test_new_N6_results.json`. Separate tests of actual low-N candidate matrices under independent target eigenvector sign changes verify B†M invariance and reject raw-index relabelling (`test_new_gauge_results.json`).

The N4 vacuum has a small negative raw c†Gc from cancellation (about -1.4e-17). `edge_metrics.csv` preserves this signed value and records the sum of absolute quadratic-form terms together with gamma12 times that sum, where gamma12 = 12 epsilon / (1 - 12 epsilon). A negative value outside this arithmetic bound fails the audit. A nonnegative interpretation is provided separately and never replaces raw matrix data. N6’s positive vacuum leakage required a distinct mutation magnitude in the negative-Gram test; the fixture forces the calibrated norm below zero, rather than treating an otherwise harmless small perturbation as invalid.


