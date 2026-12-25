# N=6,7,8,9 spectrum trajectory, finite-size extrapolation, and Lambda=19 recomparison contract

Contract ID: dqcp-n6789-spectrum-extrapolation/v1.0.0  
Date: 2026-09-02  
Project-state input: dqcp-n9-extrapolation-v1  
Status: design contract only; no final N=9 spectrum or continuum fit is claimed here.

## 1. Purpose and scientific boundary

This contract defines a provenance-preserving route from the validated N=6,7,8
fuzzy-sphere spectrum and a future completed local N=9 spectrum to:

1. non-forced cross-N trajectory hypotheses;
2. finite-size extrapolations of scaling dimensions;
3. a new comparison with the fixed DQCP Lambda=19 vst extremal-functional roots;
4. machine-readable tables that preserve every ambiguity.

The default scientific target is the 49 finite-N
K_primary_subspace_supported rows already used by the new-spectrum/bootstrap
comparison. The full N=6--9 level inventory is nevertheless retained, because
same-sector alternatives must not be discarded before a trajectory hypothesis
is assessed.

The following are hard non-claims:

- The currently incomplete N=9 run is not a complete spectrum and contributes
  no fit point.
- A common energy ordinal is not a state fingerprint.
- Energy proximity or fit quality cannot create a cross-N identity.
- K support is evidence about one finite-N subspace; it cannot identify the
  corresponding row at another N.
- Historical family metadata is a tower annotation; it cannot identify a
  cross-N state or a bootstrap branch.
- A finite-size intercept is a continuum candidate estimate, not a confirmed
  CFT operator.
- A nearest or unique-sector Lambda=19 root is not an operator identification.
- No fit, trajectory, or bootstrap edge may be selected by optimizing agreement
  with a bootstrap dimension. Trajectories and fits must be frozen before the
  Lambda=19 join.

## 2. Authoritative inputs and current state

### 2.1 Frozen completed inputs

| Priority | Source role | Current rows | Authority |
|---:|---|---:|---|
| 1 | Legacy spectrum atlas | 641 | dqcp_analysis/results/so5_ffk_atlas/spectrum_levels.csv; SHA256 809435FEAD6533F72248E98CE9A5C0B482D4B5FB48D9F9A232EFD115F2339F24 |
| 1 | N=8 paper-style identification | 180 inventory rows, 97 paper-view rows | dqcp_analysis/results/paper_style_spectrum_identification/ |
| 1 | K-supported new-spectrum scope | 49 rows | dqcp_analysis/results/bootstrap_new_spectrum_compare/all_level_summary.csv |
| 1 | Existing non-lossy bootstrap edges | 49 edges | dqcp_analysis/results/bootstrap_new_spectrum_compare/candidate_edges_full.csv |
| 1 | Raw Lambda=19 vst roots | 57 | C:/Users/researcher\Documents\SO5DQCP\figure_work\dqcp_vst_lambda19_spectrum_raw.csv; SHA256 86636ED2DFF06B7B1C5B73F85BAA2BB9BA7B6700B62C90A5AD5203A6E50EAB12 |
| 2 | Existing trajectory hints | 22 hypotheses, 49 memberships | trajectory_hypotheses.csv and trajectory_memberships.csv in bootstrap_new_spectrum_compare |
| 2 | Previous contracts | n/a | bootstrap_new_spectrum_comparison_contract_20260902.md and paper_style_spectrum_identification_contract_20260902.md |

The atlas contains N=6,7,8,10. Only N=6,7,8 are finite-size inputs to
this contract. The published N=10 catalogue is retained as historical metadata
only and is prohibited as a fit point in an N=6--9 fit.

### 2.2 N=9 run is an incomplete input

The candidate run root is:

    dqcp_analysis/local_runs/20260902T114400_n9_spectrum_local

The run is live and advanced during contract drafting. At the last
read-only validation, 2026-09-02T16:10:47+08:00, it contained completed
sector CSV/JSON pairs for sectors 1--4, each with 50 rows, hence 200 raw rows
out of the requested 20 x 50. This observed count is a mutable run-status
checkpoint, not a frozen regression fixture. A later implementation must
re-read the run rather than expect 4/20. There is no accepted 20-sector merge
or current-normalized N=9 spectrum at this checkpoint. Partial rows may appear
only in a run-status table; they must not enter trajectory construction,
fitting, or bootstrap comparison.

The existing files results/so5_dqcp_ope_nm9.csv and
results/so5_dqcp_ope_nm9_levels.csv are an older OPE calculation with a
different purpose and schema. They are not substitutes for the unfinished
20-sector local spectrum.

### 2.3 Admission gate for the future N=9 snapshot

A finalized N=9 snapshot becomes admissible only if all of the following pass:

1. Exactly 20 sector CSVs and 20 matching sector JSONs are present.
2. Each CSV has exactly 50 rows and each JSON reports exit_code=0 and
   termination=completed.
3. The lossless merged raw inventory contains exactly 1000 unique raw keys;
   equal energies are not deduplicated.
4. Every sector satisfies the existing memory/time guards and the maximum
   Hamiltonian residual is below 5e-7.
5. Vacuum, SO(5) current, and stress rows are identified by explicit row keys
   and quantum-number evidence, not by choosing the energy closest to a desired
   scaling dimension.
6. The normalization

       Delta_i = 2 (E_i - E_vac) / (E_J - E_vac)

   is finite and uses those explicit vacuum and current keys. It produces
   Delta_vac=0 and Delta_J=2 by construction.
7. The stress validation and all other anchor checks in
   n9_local_spectrum_checkpoint_20260902.md pass.
8. Canonical representation, integer spin, and parity are resolved for every
   row admitted to a target comparison sector. No unresolved C2 placeholder is
   allowed there.
9. The finalized normalized CSV, validation report, source manifest, and their
   SHA256 hashes are frozen as a new snapshot.

Failure of any item gives n9_admission_status=failed_closed. Partial successful
sectors remain useful compute checkpoints but are not partially pooled with
N=6--8.

## 3. Stable identities, canonical fields, and exact joins

### 3.1 Level identities

For N=6--8 the stable key is:

    (atlas_snapshot_id, norb, record_id)

The atlas join must use exact (norb, record_id). Representation, spin, parity,
normalization, and Delta are audit fields. Delta agreement for an existing
enrichment join is required within 5e-12. A failed exact join is never repaired
by nearest energy.

For N=9 the stable raw key is:

    (n9_run_snapshot_id, sector_index, state_index)

A future normalized record_id may be added, but it cannot replace the raw key.
The normalized row must retain source CSV, source row, raw energy, all exact
sector labels, basis dimension, and residual. The exact join from the
normalized inventory back to the 1000-row merge uses
(sector_index,state_index), not Delta.

Within a fixed N define the canonical sector key:

    q = (so5_rep_canonical, spin, fuzzy_parity)

Representation is a string, so 35 and 35prime remain different. Spin is an
integer. Fuzzy parity is + or -. The N=9 channel ordinal is assigned within q
by full-precision normalized Delta with the raw key as a deterministic tie
breaker. That tie breaker is for serialization only and is not physical
evidence that separates a degenerate block.

### 3.2 Exact enrichment order

The extrapolation target registry is built as follows:

1. Start from the exact 49 fuzzy_level_id rows in all_level_summary.csv.
2. Join each row to the atlas by exact (norb,record_id).
3. Join paper-style N=8 evidence only by exact (norb,record_id).
4. Join K evidence only by exact (norb,record_id).
5. Link the future N=9 normalized rows to their raw run rows only by
   (sector_index,state_index).

Representation, spin, parity, and Delta mismatches at steps 2--4 are hard
validation failures. There is no Delta-only fallback and no fuzzy string
matching of operator names.

### 3.3 Normalization compatibility

Every fit member must have normalization=Delta_J=2_current_calibration or an
explicitly audited equivalent. Published current-normalized N=10 dimensions
are not silently treated as a local N=10 fit point. Raw energies, OPE
coefficients, and scaling dimensions are different quantities and cannot share
a fit.

The Ritz residual h_residual is a solver diagnostic, not automatically a
one-sigma error on Delta. Unless a producer supplies a validated eigenvalue
error bound and its propagation through current normalization, numerical
uncertainty_status is unavailable_from_residual_only rather than zero.

## 4. Non-forced trajectory graph

### 4.1 Complete candidate-edge preservation

For each target sector q occurring among the 49 K-supported seed rows, retain
every validated level in that sector at N=6,7,8,9 as a candidate-pool row.
For every ordered size pair N_left < N_right in the primary window, emit the
Cartesian set of same-sector edges satisfying exactly:

    rep_left    = rep_right
    spin_left   = spin_right
    parity_left = parity_right

Delta is not part of edge creation. This produces a lossless
cross_n_candidate_edge table. Edges with no evidence beyond sector equality
remain sector_only_unranked; they are retained but are not automatically used
in a fit.

For each edge record all available evidence separately:

- exact common legacy cross_n_track_id;
- same channel ordinal;
- explicit state fingerprint or overlap, if a future source supplies one;
- family consistency;
- K classifications at the two endpoints;
- endpoint degeneracy-block IDs;
- ordinal difference;
- Delta step and its rank, as diagnostics only.

No maximum Delta step, nearest-energy rule, greedy assignment, Hungarian
matching, or one-to-one constraint may delete an edge. A row may participate
in multiple edges and multiple trajectory hypotheses.

### 4.2 What existing evidence can and cannot do

| Evidence | May do | Must not do |
|---|---|---|
| Exact common cross_n_track_id at N=6--8 | Create an atlas_ordinal_hint hypothesis and a deterministic regression fixture | Claim a state fingerprint; override an ordinal change, degeneracy, or contradictory fingerprint |
| N=9 q plus the same channel ordinal | Create n9_ordinal_continuation_hint | Fill a missing row by closest Delta or prove that the N=9 state is the same operator |
| Explicit cross-N state fingerprint/overlap | Create a higher-evidence fingerprint hypothesis under its own validated producer contract | Delete competing ordinal edges or retroactively alter source rows |
| family_id and parent_track_id | Annotate a historical tower/family relation and test family consistency | Create a cross-N membership, repair a missing size, or select a bootstrap root |
| K_primary_subspace_supported | Seed the new-spectrum target and describe endpoint evidence | Identify another-N row, force K consistency along a path, confirm a CFT primary, or select a bootstrap root |
| Delta smoothness, fit residual, bootstrap proximity | Rank or diagnose already-created hypotheses | Create an edge, choose a path, or resolve identity |

The N=9 member of a K-seeded path need not itself have a K calculation.
Instead it carries K_status=not_evaluated_at_N9. The track remains a
finite-N K-seeded candidate, not a K-confirmed four-size trajectory.

### 4.3 Hypothesis and path statuses

A trajectory_hypothesis has one of these statuses:

- fingerprint_supported: a separate validated state-fingerprint source
  supports the memberships, with no contradiction;
- ordinal_provisional: exactly one same-ordinal member is present at every
  claimed size and no recorded degeneracy/order warning makes that ordinal
  unique only by serialization;
- ambiguous_branch_set: more than one membership/path remains admissible;
- conflicted_evidence: a fingerprint and ordinal/family hint disagree;
- insufficient_sizes: fewer sizes than required for the requested fit;
- singleton: only one size is present.

The current atlas method remains atlas_ordinal_hint and
provisional_not_state_fingerprint. Existing 49-row memberships are not
upgraded merely because N=9 supplies a smooth-looking point.

A path is a separate row set under one hypothesis. It contains at most one
level per N. All admissible paths are preserved. The builder must not select
the path with the smallest fit residual or the closest bootstrap root.

## 5. Near-degeneracy, insertions, and ordinal changes

Near-degenerate states and changes in sector cardinality make an ordinal label
especially fragile. The following fail-safe policy is mandatory:

1. Preserve any producer-declared degeneracy_group_id and the declared energy
   or Delta tolerance in the source manifest.
2. If no physical near-degeneracy tolerance was declared before comparison,
   use 5e-12 only to detect numerical ordering ties and set the broader
   near_degeneracy_status=not_assessed. Do not invent a physics-scale threshold
   after looking at Lambda=19.
3. Every member of a declared/tied block remains a candidate. The raw ordinal
   and deterministic tie-break order remain stored, but do not uniquely
   identify a state inside the block.
4. If a block intersects a provisional path, materialize the alternatives as
   an ambiguous_branch_set. Fit each eligible branch separately and carry the
   branch spread into the robustness envelope.
5. If sector cardinality changes between sizes, if an ordinal is missing, or
   if a fingerprint moves from ordinal k to another ordinal, retain both the
   old ordinal edge and the alternative edges. Record
   ordinal_change_status; do not shift all later ordinals silently.
6. A fingerprint-supported path may be reported separately from an ordinal
   path, but the original ordinal hypothesis and candidate edges are never
   overwritten.
7. If no evidence resolves an ordinal change, no unique continuum estimate is
   emitted. Branch-resolved diagnostics may still be emitted with
   continuum_identity_status=ambiguous.

The absence of a flagged near-degeneracy is not a state-identification proof,
because the current sources contain no cross-N wavefunction fingerprints.

## 6. Fit eligibility and model contract

### 6.1 Primary and sensitivity windows

The primary window is N=6,7,8,9.

This choice is mandatory for the contract result because four distinct points
allow:

- a two-parameter linear 1/N main model with two residual degrees of freedom;
- a three-parameter 1/N+1/N^2 sensitivity model with one residual degree of
  freedom;
- four meaningful leave-one-out fits of the linear model;
- a separate late-size N=7,8,9 linear-window check.

N=7,8,9 is the late-window sensitivity analysis, not the primary result.
Although it may reduce small-N corrections, its three points exactly saturate
the quadratic model and leave no residual degree of freedom. It therefore
cannot support the required model-spread and LOOCV package by itself.

### 6.2 Minimum point rules

For a given path:

| Available distinct sizes | Authorized output |
|---|---|
| All of 6,7,8,9, exactly one member each | Primary linear fit, quadratic sensitivity, linear LOOCV, N=7--9 window sensitivity |
| Any three distinct sizes | Linear trend diagnostic only; never contract_primary |
| N=7,8,9 only | late_window_linear_diagnostic; quadratic fit prohibited as an uncertainty estimate |
| One or two sizes | No extrapolation |

The primary fit requires four points even though a line is algebraically
identifiable from two. This is a reliability requirement, not a mathematical
claim that three-point fits are impossible.

If a path is fingerprint_supported or ordinal_provisional, it may have its own
fit. If it is an ambiguous_branch_set, every four-point branch may be fit, but
the output is branch-resolved and no branch is designated best. A
conflicted_evidence path is withheld from the primary summary.

### 6.3 Frozen models

Let x_N=1/N and y_N=Delta_N. Use unweighted ordinary least squares:

Main model M1:

    y_N = a_1 + b_1 x_N

Sensitivity model M2:

    y_N = a_2 + b_2 x_N + c_2 x_N^2

The continuum candidates are a_1 and a_2 at x=0. Unweighted fitting is the
default because the current data do not provide comparable stochastic
one-sigma uncertainties. An inverse-variance fit is allowed only as an
additional sensitivity result if every point has a validated, same-meaning
Delta uncertainty; it cannot replace M1.

No higher polynomial, nonlinear exponent fit, or bootstrap-informed prior is
authorized by v1. Adding one requires a contract version bump.

### 6.4 Mandatory residual and holdout diagnostics

For each valid four-point path record:

- fitted values and residuals at every N;
- RSS and residual RMSE for M1 and M2;
- degrees of freedom, exactly 2 for M1 and 1 for M2;
- the N=6--9 M1 intercept a_1;
- the N=6--9 M2 intercept a_2;
- the N=7--9 linear intercept a_late;
- four M1 leave-one-out intercepts a_1_minus_N;
- four held-out predictions and residuals;
- LOOCV RMSE;
- the N=9 holdout residual from fitting M1 to N=6,7,8, which is the
  pre-N=9 forecast diagnostic.

Quadratic leave-one-out training sets have three points for three parameters.
They are saturated and are not used to define an uncertainty. N=7--9 linear
leave-one-out folds likewise have only two training points and are not used in
the robustness envelope.

## 7. Conditioning and uncertainty language

### 7.1 Conditioning

For each model form its raw design matrix in x=1/N. For the conditioning audit,
divide each design column by its Euclidean column norm and compute singular
values of the scaled matrix.

Use the rank tolerance:

    tol_rank = eps_float64 * max(n_rows,n_columns) * sigma_max

Report numerical rank, kappa_2=sigma_max/sigma_min, and the continuum
extrapolation leverage

    A_0 = sqrt(v_0^T (X^T X)^(-1) v_0),

where v_0=(1,0) for M1 and (1,0,0) for M2 in the raw x basis.

Statuses are:

- rank_deficient: withhold the fit;
- ill_conditioned: kappa_2 >= 1/sqrt(eps_float64); withhold from the robustness
  envelope;
- conditioning_warning: 1e6 <= kappa_2 < 1/sqrt(eps_float64);
- conditioning_pass: kappa_2 < 1e6.

Every failed/warning fit row remains in the output with its diagnostics.

### 7.2 Component spreads

For every valid branch define:

    model_spread  = abs(a_2 - a_1)
    window_spread = abs(a_late - a_1)
    loo_spread    = max_N abs(a_1_minus_N - a_1)

Across admissible branches define branch_spread as the range of valid primary
M1 intercepts. If branch alternatives are known to be incomplete, report
branch_uncertainty_status=not_exhaustive rather than a zero spread.

### 7.3 Robustness envelope, not a confidence interval

For a branch, form the estimator set from every valid:

- N=6--9 M1 intercept;
- N=6--9 M2 intercept;
- N=7--9 M1 intercept;
- N=6--9 M1 leave-one-out intercept.

The branch envelope is the minimum and maximum of this set. The trajectory
envelope is the minimum and maximum over all admissible branch envelopes.
Report the primary a_1 together with asymmetric distances to those endpoints.

This envelope measures window/model/holdout/explicit-branch sensitivity. It is
not a 68% or 95% confidence interval and must not use sigma notation.

If validated per-point numerical bounds become available, propagate them
separately as a worst-case linear-estimator bound

    u_num = sum_i abs(w_i) u_i,

where the w_i are the intercept weights for the relevant linear least-squares
estimator. Expand the displayed envelope by u_num and retain the unexpanded
finite-size envelope. If such bounds are unavailable, u_num is null and the
status is unavailable; it is never set to zero from h_residual alone.

Formal OLS standard errors may be stored as algebraic diagnostics, but the
four-point sample is too small and non-stochastic to interpret them as
frequentist coverage.

## 8. Lambda=19 recomparison

### 8.1 Freeze order and parity scope

The trajectory graph, path statuses, fit tables, and continuum estimates must
be written and hashed before reading Lambda=19 dimensions. This prevents
bootstrap agreement from influencing state matching or model selection.

Only a trajectory with constant fuzzy parity + enters the vst comparison.
Parity - trajectories remain in the fit/disposition tables with
bootstrap_scope_status=out_of_scope_odd_fuzzy_exchange.

The bootstrap export has no spacetime-parity column. Its channel suffix
describes spin selection and must not be copied into bootstrap parity.
bootstrap_parity_status remains unavailable.

### 8.2 Raw roots and exact sector join

Ingest all 57 raw Lambda=19 rows and retain the stable raw key:

    (bootstrap_snapshot_id, rule_index, raw_representation, spin, root_index)

Apply the same boundary, protected-current, stress, objective-auxiliary,
canonical-representation, and rank-one rules as
bootstrap_new_spectrum_comparison_contract_20260902.md. The current regression
is 43 eligible roots and 14 retained but ineligible roots. Every Lambda=19 root
keeps rank_one_status=diagnostic_unavailable unless a same-run diagnostic is
added.

For each parity-in-scope continuum candidate, generate an edge to every
eligible root satisfying exactly:

    trajectory.so5_rep_canonical = root.canonical_representation
    trajectory.spin              = root.spin

No Delta condition appears in the join. If no root exists, emit
no_lambda19_root. Representation-81 spin-2/spin-3 remains a coverage gap in the
fixed export.

### 8.3 Many-to-many non-identification

The continuum_bootstrap_edge table is many-to-many and preserves all co-sector
roots for every branch-resolved continuum candidate.

Assignment language follows:

1. declared_exact only for an explicit pair ID joined by provenance independent
   of Delta;
2. unique_eligible_root_in_sector means sector-level candidate only;
3. multi_root_unassigned retains all roots and identifies none.

N=10 declared pairs, family names, cross_n_track_id, K support, extrapolated
energy, and nearest residual cannot activate declared_exact.

A diagnostic-nearest edge may be selected only for display, with deterministic
tie handling as in the existing bootstrap contract. It remains
identity_status=not_identified. One root may be diagnostic-nearest for multiple
trajectories and no bipartite assignment is imposed.

### 8.4 Residuals with the continuum envelope

For the primary intercept compute:

    delta_difference       = delta_bootstrap - delta_infinity
    residual_pct           = 100 (delta_bootstrap / delta_infinity - 1)
    symmetric_residual_pct = 200 (delta_bootstrap - delta_infinity)
                             / (abs(delta_bootstrap)+abs(delta_infinity))

Evaluate the same residual expressions at both continuum-envelope endpoints
and report the ordered residual range. Bootstrap roots have no common error
model with the finite-size envelope, so no chi-square, p-value, or combined
sigma is permitted.

The inherited abs(residual_pct)<=5 display band remains descriptive only. It
does not select a path, fit, root, or operator identity.

## 9. Required non-lossy tables

An implementation must create new outputs without editing the source or
existing comparison directories.

### 9.1 source_manifest

Required fields:

    source_snapshot_id, source_role, absolute_path, sha256, bytes, data_rows,
    schema_header, producer_path, upstream_run_id, contract_version,
    authority_rank, admitted, note

### 9.2 n9_run_status

One row per requested sector, including missing/failed sectors:

    n9_run_snapshot_id, sector_index, csv_path, json_path, csv_rows,
    exit_code, termination, wall_seconds, peak_working_set_gib,
    max_h_residual, sector_status, exclusion_reason

### 9.3 level_inventory_n6789

One row per source level, including all N=6--9 inventory rows:

    level_id, source_snapshot_id, norb, record_id, sector_index, state_index,
    source_file, source_row, exact_symmetry_sector, so5_rep_raw,
    so5_rep_canonical, spin, fuzzy_parity, channel_ordinal,
    cross_n_track_id, cross_n_track_id_hint, delta_text, delta,
    energy_text, energy, normalization, h_residual, validation_status,
    family_id, parent_track_id, paper_classification, identification_code,
    k_evidence_classification, k_confidence, target_seed_status

N=9 has cross_n_track_id_hint, not an inherited atlas identity. Missing K,
family, or paper fields remain null with explicit not_evaluated/not_available
status.

### 9.4 near_degeneracy_block

    degeneracy_block_id, norb, sector_rep, sector_spin, sector_parity,
    member_count, member_level_ids, tolerance_value, tolerance_units,
    tolerance_source, assessment_status, note

### 9.5 cross_n_candidate_edge

    edge_id, left_level_id, right_level_id, n_left, n_right,
    canonical_representation, spin, parity, sector_join_status,
    same_cross_n_track_id, same_channel_ordinal, ordinal_difference,
    fingerprint_status, fingerprint_value, family_consistency,
    left_k_status, right_k_status, left_degeneracy_block_id,
    right_degeneracy_block_id, delta_step, abs_delta_step_rank,
    edge_evidence_tier, edge_status, note

All same-sector edges in the target sectors are retained.

### 9.6 trajectory_hypothesis and trajectory_membership

    trajectory_hypothesis:
      trajectory_id, target_seed_id, sector_rep, sector_spin, sector_parity,
      method, status, sizes_present, branch_count, ambiguity_reason,
      fingerprint_source_id, fit_eligibility_status, note

    trajectory_membership:
      trajectory_id, branch_id, level_id, norb, membership_basis,
      membership_rank, membership_status, evidence_conflict_status

### 9.7 finite_size_fit and fit_diagnostic

    finite_size_fit:
      fit_id, trajectory_id, branch_id, window_id, sizes, model_id,
      n_points, n_parameters, dof, intercept, coefficient_1_over_n,
      coefficient_1_over_n2, rss, residual_rmse, numerical_rank,
      kappa_2_scaled, continuum_leverage, conditioning_status,
      fit_status, continuum_identity_status

    fit_diagnostic:
      fit_id, diagnostic_type, held_out_n, observed_delta, predicted_delta,
      residual, loo_intercept, diagnostic_status

### 9.8 continuum_estimate_summary

    continuum_candidate_id, trajectory_id, branch_status,
    primary_fit_id, delta_infinity_primary, model_spread, window_spread,
    loo_spread, branch_spread, envelope_lower, envelope_upper,
    numerical_bound_lower, numerical_bound_upper,
    uncertainty_language, bootstrap_scope_status, summary_status

### 9.9 bootstrap_root and continuum_bootstrap_edge

bootstrap_root follows the 57-row schema and filtering semantics of the
existing comparison contract.

    continuum_bootstrap_edge:
      edge_id, continuum_candidate_id, bootstrap_root_id,
      canonical_representation, spin, fuzzy_parity,
      bootstrap_parity_status, delta_infinity_primary, envelope_lower,
      envelope_upper, delta_bootstrap, delta_difference, residual_pct,
      residual_pct_envelope_lower, residual_pct_envelope_upper,
      symmetric_residual_pct, assignment_tier, assignment_status,
      diagnostic_nearest, ambiguity_group_id, within_inherited_5pct_band,
      identity_status, comparison_eligible, note

### 9.10 disposition and validation_report

Disposition rows must cover at least partial N=9, failed joins, missing sizes,
ambiguous branches, rank deficiency/conditioning failure, odd fuzzy parity,
no Lambda=19 root, excluded raw roots, and unavailable numerical uncertainty.
The validation report records every gate with expected, observed, pass/fail,
and evidence path.

## 10. Regression counts already knowable

These counts are frozen fixtures for the completed pre-N=9 inputs:

### 10.1 Atlas inventory

| Scope | Rows |
|---|---:|
| N=6 | 179 |
| N=7 | 153 |
| N=8 | 180 |
| N=6--8 total | 512 |
| N=10 historical reference, excluded from fits | 129 |
| Full atlas | 641 |

All 641 (norb,record_id) keys are unique. Among N=6--8 there are 203 distinct
ordinal track IDs with these exact size patterns:

| Sizes present | Track IDs |
|---|---:|
| 6 only | 23 |
| 6,7,8 | 142 |
| 6,8 | 14 |
| 7,8 | 11 |
| 8 only | 13 |

Thus 142 all-spectrum ordinal hints could at most become four-point N=6--9
primary candidates after an unambiguous N=9 admission. This is an upper bound,
not a predicted N=9 count.

### 10.2 K-supported target registry

The current target contains 49 exact finite-N rows:

| N | Rows |
|---:|---:|
| 6 | 19 |
| 7 | 15 |
| 8 | 15 |

It contains 24 parity+ and 25 parity- rows, spanning 22 distinct ordinal track
IDs:

| Sizes present | Target track IDs |
|---|---:|
| 6 only | 5 |
| 6,7 | 2 |
| 6,8 | 2 |
| 7,8 | 3 |
| 6,7,8 | 10 |

Only the 10 existing 6,7,8 target tracks can become four-point primary fits by
adding N=9 without changing the primary-window rule. Five of those ten have
parity+. Under the fixed Lambda=19 sector coverage, one of the five is
representation-81 spin-3 with no eligible root, so at most four current
K-target primary trajectories can both pass the four-size ordinal prerequisite
and have a Lambda=19 co-sector root. All are upper bounds pending N=9 and
ambiguity review.

### 10.3 Existing bootstrap regression

The pre-extrapolation comparison contains:

- 57 raw Lambda=19 roots: 43 eligible and 14 retained ineligible;
- 49 fuzzy/root candidate edges;
- 25 odd-parity fuzzy dispositions;
- 5 parity-even levels with no Lambda=19 root;
- 19 parity-even levels with a root sector;
- 17 multi-root-unassigned fuzzy rows and 2 unique-root-sector fuzzy rows;
- 47 multi-root edges and 2 unique-sector edges;
- edge counts N=6: 23, N=7: 14, N=8: 12.

The N=8 paper-style outputs remain 180 inventory rows, 97 paper-view rows,
15 P_K rows, and 12 bootstrap edges.

### 10.4 Counts deliberately unknown until N=9 completes

The following have no accepted value now:

- admitted N=9 normalized low-energy comparison rows;
- N=9 canonical sector and ordinal counts;
- N=9 near-degeneracy blocks;
- cross-N candidate-edge count after N=9 admission;
- number of unique or ambiguous four-size paths;
- number of valid M1/M2 fits;
- continuum estimates and their envelopes;
- continuum/Lambda=19 edge count and recomparison residuals.

No placeholder zero may be used for these quantities.

## 11. Validation gates for a later implementation

The implementation must fail closed unless:

1. Source hashes and pre-N=9 regression counts in section 10 match.
2. The future N=9 source passes every admission gate in section 2.3.
3. Exactly 1000 N=9 raw keys survive lossless merge; there is no energy
   deduplication.
4. Every normalized N=9 row joins exactly to one raw key.
5. The current normalization uses explicit vacuum/current keys and all target
   rows have finite Delta.
6. Every cross-N edge has exact representation, spin, and parity agreement.
7. Every same-sector candidate edge in the declared target sectors is present;
   rejected/unused edges remain recorded.
8. No trajectory membership was created from Delta proximity, fit residual,
   bootstrap residual, or a global one-to-one assignment.
9. Legacy cross_n_track_id, family fields, paper labels, and K fields are
   preserved unchanged and remain separate evidence columns.
10. Every primary fit has exactly N=6,7,8,9, one row per size, and a constant
    sector key.
11. Every primary fit has valid M1, M2, M1 LOOCV, N=7--9 sensitivity, rank, and
    conditioning diagnostics.
12. A three-point or saturated quadratic fit is never labeled
    contract_primary or used as the sole uncertainty estimate.
13. Every known branch is fitted or explicitly disposed; no smallest-RSS
    branch is silently selected.
14. Every robustness interval is labelled non-statistical and all unavailable
    numerical-error components remain null, not zero.
15. The trajectory/fit outputs are frozen and hashed before the Lambda=19 join.
16. All 57 raw bootstrap roots are retained with the existing 43/14 eligibility
    regression.
17. No parity- trajectory produces a bootstrap edge.
18. Every continuum/bootstrap edge has exact representation/spin agreement,
    and every eligible co-sector root is preserved.
19. Multi-root sectors remain unassigned and diagnostic-nearest never changes
    identity_status.
20. No N=10 point or Lambda=23 source enters the fit or recomparison.

## 12. Explicitly unresolved requirements for final N=9

Before this contract can produce results, the N=9 workstream must provide:

1. the completed 20-sector run and per-sector validation;
2. a lossless 1000-row merge with stable raw keys;
3. explicit vacuum, current, and stress row IDs and the current-normalization
   audit;
4. the normalized N=9 spectrum with canonical representation, spin, parity,
   exact sector, channel ordinal, and full raw provenance;
5. a declared degeneracy/ordering assessment, including its tolerance or an
   explicit not_assessed status;
6. a source manifest and validation report with hashes;
7. a statement whether any true cross-N state fingerprint/overlap exists.

If item 7 remains unavailable, the final analysis may still report
ordinal-provisional, branch-resolved extrapolation diagnostics, but it must
continue to say that cross-N state identity is not established.

## 13. Implementation boundary and change control

This task writes only the design contract. It does not run final fits, choose
trajectory branches, overwrite existing result tables, or claim an N=9
spectrum.

Changes to N=9 admission, normalization, target scope, candidate-edge
generation, evidence precedence, point minima, primary/sensitivity windows,
fit models, uncertainty envelope, parity scope, bootstrap root filtering, or
assignment tiers require a minor or major contract-version bump. Pure display
changes that preserve all rows and invariants may use a patch bump.

## 14. State delta

COMPLETED:

- Defined a non-lossy same-sector trajectory graph with no energy-only join.
- Selected N=6--9 as the primary window and N=7--9 as a sensitivity window.
- Fixed M1/M2, LOOCV, conditioning, branch, and robustness-envelope semantics.
- Reused the Lambda=19 parity/root non-identification contract for continuum
  recomparison.
- Recorded all regression counts knowable before N=9 completes.

EVIDENCE:

- 641-row legacy atlas and exact N=6--8 track census.
- 49-row K-supported target, 22 current track hypotheses, and 49 current
  bootstrap edges.
- Fixed 57-row Lambda=19 raw export.
- Mutable partial local N=9 run; the last validation observed 4 of 20
  completed sectors (200 raw rows), but this count is not a frozen fixture.

NEW CONCLUSION:

- N=6--9 is the only available window that supports the full required
  four-point linear/quadratic/LOOCV package. N=7--9 is scientifically useful
  for late-size sensitivity but statistically insufficient as the primary
  contract window.

UNRESOLVED:

- Final N=9 admission, canonical normalization, degeneracy assessment,
  four-size memberships, fits, and all continuum/bootstrap numerical results.

FILES CHANGED:

- docs/n6789_spectrum_extrapolation_contract_20260902.md
