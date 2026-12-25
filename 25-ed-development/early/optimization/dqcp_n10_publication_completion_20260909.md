# SO(5) DQCP N=10 publication-data completion — 2026-09-09

## Decision

The finite-size N=10 numerical dataset is complete and publication-auditable.
The current coupling is retained: **NO-TUNE**, and no new N=10 ED is required.

This decision does not promote the continuum extrapolation envelopes to
statistical confidence intervals. Continuum values remain conditional
model/window/leave-one-out diagnostics and must be described that way.

## Immutable implementation identity

- Project branch: `codex/so5-dqcp-n11-census-scale`
- Builder revision: `939818fbea620d9b91aba084e0c6d112dd19f4a8`
- Local frozen-input mirror:
  `optimization/n10_publication_bundle_inputs_20260909`
- Final local bundle:
  `optimization/n10_publication_bundle_20260909_939818f`
- Coupling assessment:
  `optimization/n10_coupling_assessment_20260909_939818f`
- Reproducible assessment builder:
  `optimization/n10_coupling_assessment_tool_20260909/build_assessment.py`

The first real-input build exposed two test-fixture/schema mismatches: upstream
validation checks are objects rather than strings, and `fS/fT` is derived from
the projected S and T amplitudes rather than stored in the raw projected-OPE
row. Both were repaired with fail-closed regression tests before this release.

## Integrity and reproducibility

- 36 exact upstream inputs were downloaded read-only from cluster-example.
- Every input passed the builder's embedded SHA-256 release contract.
- The bundle contains 27 scientific CSV files and 33 total files.
- `validate`: PASS.
- `PACKAGE.sha256`: PASS.
- A second clean build at the same revision produced identical SHA-256 values
  for all 33 files.
- The independent final review returned `PASS` after verifying the corrected
  calibration/training labels and all claim-limit disclosures (confidence
  0.99).
- `PACKAGE.sha256` file SHA-256:
  `bbc7268340dbe300ae79771bebdd9d99437af96434721e4338b92470e6424646`.
- `artifact_manifest.json` SHA-256:
  `454aec57dfde6752d46458e76a756f54233e9087001a5add965299a9071667d3`.
- Coupling `ASSESSMENT.sha256` file SHA-256:
  `8caffe8af09923ac2162711eb3ba800345da6757d8dac3bcfdf11e3b14dee6a1`.
- `coupling_decision.json` SHA-256:
  `58e7b245c49674a8a65ecab26bd5b84f0b2aa9b9a214b062a0546369b646acaf`.

No remote file was modified and no Slurm job was submitted during this local
assembly. The expensive upstream calculations remain identified by their
immutable cluster-example paths and hashes in `source_ledger.csv`.

## N=10 finite-size result table

Normalization: `paper_unit_2pt`.

| Observable | N=10 value | Role / limitation |
|---|---:|---|
| `Delta_phi` | 0.5852195872 | prediction |
| `Delta_S` | 2.8313380189 | prediction |
| `Delta_T` | 1.4576554405 | prediction |
| `Delta_J` | 2.0000000000 | current normalization calibration |
| `Delta_stress` | 2.9999976503 | coupling training condition |
| projected `Delta_Tprime` | 4.3508467834 | H expectation; not an exact eigenvalue |
| projected `f_phi_phi_S` | 0.1911910042 | prediction |
| projected `f_phi_phi_J` | 0.7575851750 | prediction under stated normalization |
| projected `f_phi_phi_T` | 1.1861770872 | prediction |
| projected `f_phi_phi_stress` | 0.1268928738 | prediction under stated normalization |
| projected `f_phi_phi_Tprime` | 0.0602687870 | projected-state prediction |
| projected `f_S/f_T` | 0.1611825133 | derived; bootstrap comparison conditional |

## Numerical quality gates

- Spectrum: 703 levels, including 206 inside `Delta <= 5.5` and 497 retained
  outside the fit window.
- Maximum H residual: `7.87e-13` inside the analysis window and `2.26e-7`
  over all 703 retained levels; the latter is dominated by outside-window
  states.
- KK: all 61 channel diagnostics PASS; all are cutoff-closed, with no
  eigensolver-cutoff sensitivity and no nested missing source state.
- Threshold scan: 9 channels x 23 thresholds = 207 points; 6 PASS, 3 WARN,
  0 FAIL. WARN channels are `n10_ch_0012`, `n10_ch_0022`, and
  `n10_ch_0030`; all three are classification-policy sensitivity and have
  `heavy_ed_required=false`.
- Generator: rank `2/2`, condition `4585.85 < 1e5`, calibration residual
  `4.44e-16`; accepted, holdout, non-regression and condition gates all PASS.
- Exact structural census: 20 sectors and 10 parity pairs; independent
  generating-function and character/Burnside dimensions agree exactly.
- Projected T-prime variance: `0.0009766566`. The dimension-scale width
  `alpha_current*sqrt(variance)=0.0192440`, or `0.4423%` of its projected
  dimension, is reported as a diagnostic rather than hidden.

## Coupling decision

- Package convention: `u0=1`, `v0=-0.9437`; this corresponds to the paper's
  positive physical ratio `V/U=0.9437` under the package sign convention.
- `alpha_current=0.6157798464` converts energy gaps to scaling dimensions and
  enforces `Delta_J=2`; it is not another Hamiltonian coupling.
- Stress training error is only `2.35e-6`, far below the preregistered
  `1e-3` local-tuning trigger.
- A linear `1/N` fit to N=6--9 was used to predict N=10. Across the 12 bundled
  observables the maximum relative error is `1.117%`, below the `2%` review
  threshold.
- The three threshold WARN channels are not core S/phi/T/J/stress/T-prime OPE
  failures and do not request heavy ED.

All coupling hard gates therefore pass. The reproducible decision in
`coupling_decision.json` is `NO_TUNE`, with `new_ed_required_now=false`.

## If a later coupling pilot is scientifically triggered

A new ED campaign requires all of the following: a key paper claim is affected;
a reproducible numerical or coverage failure remains after re-labelling and
fit/window checks; a preregistered local sensitivity model predicts at least a
5% independent-holdout improvement without breaking the stress training
condition; and the minimum required sectors are identified.

Resource policy:

1. Run one representative parameter/sector pilot with CPU, wall time, RSS,
   cgroup memory peak, swap and OOM telemetry.
2. Size each task from measured scaling, then distribute independent
   `parameter point x channel/sector` tasks as a Slurm array across idle
   `small` nodes.
3. Do not reserve idle CPUs that have no useful independent work.
4. Give every task a create-only writer root and SHA receipt; merge with one
   CPU and exact-set validation.
5. Expand beyond the pilot only if the preregistered scientific improvement
   gate passes.

## Claim limits that must accompany publication use

- The full N=10 finite-size tables are validated; continuum extrapolations are
  conditional diagnostics, not statistical confidence intervals.
- `Delta_J` and `Delta_stress` are calibration/training quantities, not
  independent confirmations.
- The three threshold WARN classifications remain WARN.
- The projected T-prime is not identical to either raw energy eigenstate.
- Individual projected OPE coefficients are not directly comparable to
  bootstrap `lambda_eff` values until the full two-point/CG/phase mapping is
  established.
