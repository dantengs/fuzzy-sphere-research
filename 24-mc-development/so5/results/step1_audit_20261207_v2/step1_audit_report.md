# Blind Step 1 chain audit

- Status: **UNIDENTIFIED / NO_GO_FREEZE**
- No ED/reference inputs; no QMC jobs; no historical report overwritten.
- Policy: `{"version": 1, "delta_g_budget": 0.03, "existence_probability_min": 0.9, "fit_pvalue_min": 0.01, "fit_reduced_chi2_max": 2.0, "familywise_alpha": 0.05, "equivalence_sigma": 2.0, "thermal_absolute_budgets": {"R_perp": 0.003, "R_tilde": 0.003, "R_iso": 0.003, "Binder": 0.01, "lambda_pi2": 0.003, "A_rel": 0.001, "S_curr0": 1e-05}, "thermal_S0_relative_budget": 0.01, "thermal_energy_per_N_budget": 0.005, "model_policy": "Conservative full-model certification: every declared correction model/window/observable and nuisance profile must pass; an unidentified nuisance is not proof that gc itself is unidentified.", "required_independent_families": ["dimensionless", "realspace_or_Binder"], "interpretation": "Predeclared engineering error budgets, not critical exponent priors or confidence coverage guarantees."}`

## Gates

| Check | Passed |
|---|---|
| input_identity_and_completeness | True |
| thermal_equivalence | False |
| crossing_dimensionless | False |
| crossing_independent_family | False |
| model_gof_loso_identifiability | False |
| window_shift_budget | False |

## Input integrity

```json
{
  "expected_points": 55,
  "expected_cumulative": 261,
  "observed_cumulative": 261,
  "missing_files": [],
  "unexpected_files": [],
  "expected_manifests": 55,
  "observed_manifests": 55,
  "missing_manifests": [],
  "unexpected_manifests": []
}
```

Input errors: `[]`

## Thermal diagnostics

Exact paired windows; Holm-adjusted tests are not equivalence certificates.

| Metric | Observable | Tests | abs(z)>=2 | Holm rejected |
|---|---|---:|---:|---:|
| half_z | R_perp | 32 | 0 | 0 |
| half_z | R_tilde | 32 | 0 | 0 |
| half_z | R_iso | 32 | 0 | 0 |
| half_z | Binder | 32 | 2 | 0 |
| half_z | lambda_pi2 | 32 | 0 | 0 |
| half_z | S0 | 32 | 0 | 0 |
| half_z | A_rel | 32 | 1 | 0 |
| half_z | S_curr0 | 32 | 1 | 0 |
| half_z | energy | 32 | 0 | 0 |
| tail_block_z | R_perp | 55 | 3 | 0 |
| tail_block_z | R_tilde | 55 | 3 | 0 |
| tail_block_z | R_iso | 55 | 3 | 0 |
| tail_block_z | Binder | 55 | 6 | 0 |
| tail_block_z | lambda_pi2 | 55 | 1 | 0 |
| tail_block_z | S0 | 55 | 3 | 0 |
| tail_block_z | A_rel | 55 | 1 | 0 |
| tail_block_z | S_curr0 | 55 | 0 | 0 |
| tail_block_z | energy | 55 | 2 | 0 |
| matched_block_z | R_perp | 55 | 3 | 0 |
| matched_block_z | R_tilde | 55 | 3 | 0 |
| matched_block_z | R_iso | 55 | 3 | 0 |
| matched_block_z | Binder | 55 | 5 | 0 |
| matched_block_z | lambda_pi2 | 55 | 2 | 0 |
| matched_block_z | S0 | 55 | 4 | 0 |
| matched_block_z | A_rel | 55 | 4 | 0 |
| matched_block_z | S_curr0 | 55 | 3 | 0 |
| matched_block_z | energy | 55 | 2 | 0 |

## Crossings

| Observable | Sizes | Central status | Existence | Gate |
|---|---|---|---|---|
| R_perp | [16, 20] | nonunique_or_missing_crossing | 0.36 | NO_GO |
| R_perp | [20, 24] | ok | 0.7775 | NO_GO |
| R_perp | [24, 28] | ok | 0.505 | NO_GO |
| R_perp | [28, 32] | ok | 0.74 | NO_GO |
| R_tilde | [16, 20] | ok | 0.3775 | NO_GO |
| R_tilde | [20, 24] | ok | 0.5325 | NO_GO |
| R_tilde | [24, 28] | ok | 0.28 | NO_GO |
| R_tilde | [28, 32] | nonunique_or_missing_crossing | 0.4025 | NO_GO |
| Binder | [16, 20] | nonunique_or_missing_crossing | 0.005 | NO_GO |
| Binder | [20, 24] | nonunique_or_missing_crossing | 0.7525 | NO_GO |
| Binder | [24, 28] | nonunique_or_missing_crossing | 0.2925 | NO_GO |
| Binder | [28, 32] | nonunique_or_missing_crossing | 0.2675 | NO_GO |
| lambda_pi2 | [16, 20] | nonunique_or_missing_crossing | 0.3025 | NO_GO |
| lambda_pi2 | [20, 24] | nonunique_or_missing_crossing | 0.1775 | NO_GO |
| lambda_pi2 | [24, 28] | nonunique_or_missing_crossing | 0.295 | NO_GO |
| lambda_pi2 | [28, 32] | ok | 0.4825 | NO_GO |

## Models, sensitivities and raw evidence

The JSON contains complete point windows, paired diagnostics, tau CIs, correction profiles, LOSO and sensitivity propagation. No rejected or missing gate is silently treated as passing.

## Limitations

- Exact telescoping verifies representation consistency, not an independent simulation history certificate.
- Energy differences use exact dyadic products of already rounded chain means, not original energy accumulators.
- Whole-chain bootstrap cannot remove common initialization bias or certify an unobserved slower mode.
- Projection eligibility and crossing-window selection are fixed from central data in bootstrap; intervals are conditional on this selection.
- LOSO prediction errors here use full-parameter local covariance, not the optional expensive bootstrap-refit path; no coverage claim is made.
- Binder denotes <M5^4>/<M5^2>^2 throughout these analysis diagnostics; U4_single=1-Binder/3.
- Correction/LOSO models are conditional diagnostics; no external exponent or gc is supplied.
- No Step 2 dt/Theta validation or physical tuning freeze is performed here.
