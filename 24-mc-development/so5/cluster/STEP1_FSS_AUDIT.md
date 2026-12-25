# Blind Step 1 audit

This audit consumes cumulative PQMC chain data and their manifests, not old
fit reports, ED references, or external critical parameters. It submits no
jobs and never writes to its input directories. Python 3.9 is supported.

```powershell
$env:PYTHONPATH='.py39deps;.'
$env:OPENBLAS_NUM_THREADS='1'
& '.python-runtime/cpython-3.9.25-windows-x86_64-none/python.exe' -B cluster/audit_fss_step1.py `
  --raw-dir '<refinement raw directory>' `
  --parent-dir '<parent raw directory containing the three campaign subdirectories>' `
  --out-dir results/step1_audit_new_run --bootstrap 400 --seed 20261207
```

The output directory must be new or empty, disjoint from the inputs, and outside
the immutable historical campaign. Outputs are `step1_audit_report.json` and
`step1_audit_report.md`. Exit code **2** means completed but **NO_GO_FREEZE**;
exit code 0 means **GO_STEP2_DESIGN**, still **NO_GO_FREEZE**. Step 1 cannot
certify time-step or projection convergence. A missing parent directory prevents
continuation certification; it does not silently waive the parent check.

## Evidence and gates

- Expect exactly 55 manifests and 261 cumulative files. Check task/sampling
  fingerprints, chain count/order, exact accumulators, positive increments,
  fixed sampling identity and copied parents. Different exact dyadic encodings
  are compared by integer exponent alignment. JSON does not prove an unrecorded
  checkpoint/RNG execution history; telescoping alone is not such a proof.
  Output dt may differ from the plan by at most two ULPs only when it exactly
  equals theta/slices; actual/planned hexadecimal values and this exception are
  recorded. This permits arithmetic representation error, not a changed mesh.
- Common windows are `[801..2400]` and `[1601..2400]`. Continued points additionally
  supply `[801..4800]` and `[2401..4800]`. `half_z`, `tail_block_z` and
  `matched_block_z` have distinct, explicit intervals and paired whole-chain
  jackknife errors. `Binder` follows the existing ratio convention
  `<M5^4>/<M5^2>^2`; `U4_single=1-Binder/3`.
- Energy numerators use exact dyadic products of stored weights and **rounded**
  chain energy means. They do not reconstruct the original unrounded energy
  accumulator. Missing energy remains an explicit failure.
- Thermal equivalence requires `abs(change)+2*SE` below the declared observable
  budgets. Holm-adjusted p-values and tail counts are separately reported;
  nonsignificance does not establish equivalence. Budgets are in JSON `policy`:
  0.003 for ratios, 0.01 for Binder, 0.001 for relative anisotropy, 1e-5 for
  current monopole, 1% for S0 and 0.005*N for energy. They are engineering
  tolerances, not externally supplied physical parameters.
- Tau inversion uses the positive single-exponential domain `0<r1<1`; `r1=1`
  is infinite. Correlation bootstrap intervals include nonpositive/unidentifiable
  draws; they are not filtered to create artificial positive tau intervals.
- Crossings use fixed local five-point quadratic windows, p>=0.01 and
  chi2/dof<=2. Observed-data eligibility/windows stay fixed in whole-chain
  bootstrap. Missing/nonunique roots count in the denominator; existence must
  reach 90%. Direct two-sigma sign-changing linear brackets are also reported.
- The same resampled chain indices carry all observables **and all time windows**.
  Central projection eligibility is fixed; interval interpretation is conditional
  on that selection. No bootstrap can remove common initialization bias.
- Correction comparisons use F, F+c/N and F+c*N^(-(1-Delta_phi)), with free,
  profiled nuisance parameters and explicit fit domains. LOSO leaves out entire
  sizes and reports predictive uncertainty. The audit uses full-parameter local
  covariance for LOSO, explicitly not bootstrap-refit coverage. The separate
  models API supports capped, labelled bootstrap refits.
- Full model/window/observable certification is deliberately conservative. An
  unidentified correction exponent when its amplitude vanishes can reject a
  full model even when its gc profile is identified; **that does not prove gc
  itself is unidentified**. Inspect the individual profile and rejection reasons.
- Derivatives are fitted independently at every measured g and size. A slope
  whose lower confidence bound reaches zero cannot give a finite conservative
  delta_g bound. The predeclared window/model sensitivity budget is 0.03 in g.

## Compatibility changes

`analyze_fss_refine_n16_32.py` now counts `points` and `excluded`, replacing the
nonexistent `projection_valid` lookup. The misleading `half_R_perp_z` field is
replaced by the three named diagnostics above, each containing all observables.

`fss_g_cal_analysis.py` keeps diagnostic fit candidates, while reporting rejected
GOF/boundary/identification status. Crossing `existence_status` is UNTESTED until
bootstrap is supplied. The frozen summary can now be `incomplete_evidence` with
`tuning_frozen=false`: R_perp and R_iso remain one family, and missing/rejected
configured family evidence is explicitly recorded. Consumers requiring a frozen
bracket must continue to demand `tuning_frozen is True` and summary `status=ok`.

No C ABI, core sampler, propagator, or legacy operator preset was modified.
