# DQCP fuzzy-sphere all-N qualification ledger (blind V-S-T preparation)

Scope: only the four-flavour, half-filled `so5_dqcp_sp4_half_filled` calculation.
This ledger deliberately does **not** inspect or quote any bootstrap numerical target.
All `v0` entries are the Hamiltonian-sign convention used by the artifacts; with
`u0=1`, their physical statement is `V/U=-v0`.  Each accepted size is independently
current-calibrated (`Delta_J=2`) and stress checked; it is not a single fixed-
coupling finite-size sequence.

| N | canonical operator/OPE source | v0 | KK / normalization evidence | spectrum coverage | proposed use |
|---:|---|---:|---|---|---|
| 4 | `dqcp_k_projection/results/nm4_default/summary.csv` (SHA256 `b0a728…deee7`) | -0.86429 | K2 computed, but generator fit is rejected (`rank=1`, `nullity=1`, `generator_fit_accepted=false`); raw generator retained. No validated projected-OPE payload. | No canonical full-spectrum/KK atlas. | **Exclude** from all extrapolations and external-OPE work; diagnostic/regression only. |
| 5 | `dqcp_k_projection/results/nm5_projected_ope/projected_ope.csv` (SHA256 `8bee60…687c3`) | -0.86429 | Projected S/J/T/stress/T′; paper-unit two-point normalization; forward/backward projected OPE agreement and norm/orthogonality gates pass. T′ has nonzero energy variance. Generator accepted, condition `1.254e4`. | No canonical N=5 full-spectrum/merged-KK atlas. | **Conditional OPE-only supplement**. It is a locally reconstructed stress-tuned coupling, absent from the frozen N6–10 manifest. Include only in a new, hash-pinned N5–10 extension and always report N6–10 headline separately. |
| 6 | `.../n10_publication_bundle_inputs_20260909/v4/ope/input_snapshot.csv` and `v4/full_spectrum/source_manifest.csv` | -0.8617 | Validated projected OPE (SHA256 `f5b61a…aa40`); K†K coverage 185 saved spin≤4 levels; 44 primary-supported, 95 descendant-dominated, 3 mixed, 43 threshold-sensitive/mixed. Normalization `paper_unit_2pt`. | 946 normalized levels; merged coverage PASS; 96 bootstrap-comparable. | **Headline eligible** for selected low-operator OPE and spectrum finite-size analysis, but retain KK classes and no cross-N identity overclaim. |
| 7 | same v4 manifests | -0.8717 | Validated projected OPE (SHA256 `4ee7aa…4156`); 174 covered; 46 primary-supported, 93 descendant-dominated, 10 mixed, 25 threshold-sensitive/mixed. | 969 levels; PASS; 89 comparable. | **Headline eligible**, same qualification. |
| 8 | same v4 manifests | -0.8904 | Validated projected OPE (SHA256 `827d05…94b`); 164 covered; 46 primary-supported, 81 descendant-dominated, 12 mixed, 25 threshold-sensitive/mixed. | 975 levels; PASS; 85 comparable. | **Headline eligible**, same qualification. |
| 9 | `remote_results/clusterseu_prod_20260905_kk_n9_projected_ope/projected_ope.csv` (SHA256 `5a6259…8ba169`) | -0.9150 | Validated projected OPE; 157 covered; 44 primary-supported, 75 descendant-dominated, 10 mixed, 28 threshold-sensitive/mixed. Normalization and forward/backward gates recorded in payload. | 691 levels; PASS; 80 comparable. | **Headline eligible**, same qualification. |
| 10 | `remote_results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3/projected_ope.csv` (SHA256 `e7aee9…2081d`) | -0.9437 | Cache-recovery provenance hash-bound; projected OPE plus K2 threshold scan at 0.125/0.25/0.5 has no sensitivity for the three target channels. 151 covered; 45 primary-supported, 66 descendant-dominated, 6 mixed, 34 threshold-sensitive/mixed. | 703 levels; PASS; 77 comparable. | **Headline eligible**, with recovery provenance retained and T′ treated as a projected non-eigenstate. |

## Canonical evidence and fixed fields

Operator/OPE finite-size input (the current frozen headline) is exactly N=6–10:

- `optimization/n10_publication_bundle_inputs_20260909/v4/ope/input_snapshot.csv`
  (header contains `model_id,nm,u0,v0,normalization,...,delta_*,f_phi_phi_*_projected,...`).
- `optimization/n10_publication_bundle_inputs_20260909/v4/ope/validation.json`:
  PASS for coverage, source gates, row count, and forbids direct comparison of
  individual `f_phi_phi_*` with bootstrap `lambda_eff`.
- `optimization/n10_publication_bundle_inputs_20260909/v4/ope/comparability_matrix.csv`:
  dimensions are direct candidates; only `f_s_over_f_t_projected` is a conditional
  magnitude ratio; individual projected OPEs are forbidden pending a convention map.
- `optimization/n10_publication_bundle_inputs_20260909/v4/ope/finite_size_fits.csv`:
  models include `a+b/N`, `a+b/N+c/N^2`, late window, and LOO diagnostics.

Full-spectrum input is exactly N=6–10:

- `optimization/n10_publication_bundle_inputs_20260909/v4/full_spectrum/source_manifest.csv`
  binds normalized spectra with row counts N6=946, N7=969, N8=975, N9=691, N10=703.
- `optimization/n10_publication_bundle_inputs_20260909/kk/merge_summary.csv`:
  every size is PASS and gives spin≤4 K†K coverage N6=185, N7=174, N8=164,
  N9=157, N10=151.
- `optimization/n10_publication_bundle_inputs_20260909/v4/full_spectrum/validation.json`:
  PASS, but explicitly prohibits treating energy ordinal as a cross-N wave-function
  identity and labels all extrapolation envelopes non-statistical.

## Projection / OPE scope decision

The existing validated projected-OPE payloads provide only the `phi phi ->`
S/J/T/stress/T′ channels.  They do **not** establish the full external-operator
V–S–T set (e.g. independent SSS, STT, TTT/VVT convention-mapped coefficients).
The historical continuation note explicitly calls TTT/VVT provisional and SSS/STT
undetermined; no existing number must be promoted into the blind comparison.

Therefore the blind V–S–T contract should require new external-OPE outputs with:
projected-state coefficients (including phase), two-point normalization,
Clebsch/Wigner–Eckart convention metadata, forward/backward conjugacy, and KK
closure/threshold/cutoff evidence.  Compute only channels required by the frozen
comparison schema after it is known; do not repeat the validated phi-phi work.

## Recommended inclusion rules

1. Headline dimensions and current phi-phi OPE trends: N=6,7,8,9,10 only.
2. Full-spectrum trajectories: N=6–10 only; primary-supported rows are the
   cleanest primary evidence, while all other classes remain labelled rather than
   discarded to improve agreement.
3. N=5 may be an explicitly labelled OPE-only `N5–10` sensitivity extension,
   after freezing its local-reconstruction provenance and SHA256.  It cannot enter
   the full-spectrum fit.
4. N=4 and all O(5)-vector / Ising artifacts are out of scope.
5. The coupling decision must use within-fuzzy-sphere holdouts / calibration and
   KK quality gates, never bootstrap residuals.
