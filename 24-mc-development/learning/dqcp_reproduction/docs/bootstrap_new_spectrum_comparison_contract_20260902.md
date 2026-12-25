# Provenance-preserving comparison contract: new fuzzy-sphere K-supported levels versus the Lambda=19 DQCP `vst` bootstrap spectrum

Contract ID: `dqcp-bootstrap-new-spectrum-compare/v1.0.0`  
Date: 2026-09-02  
Project-state input: `dqcp-new-spectrum-bootstrap-v1`  
Status: design contract; the full numerical comparison is intentionally not implemented here.

## 1. Purpose and non-claims

This contract defines how the 49 finite-size, newly `K_primary_subspace_supported` fuzzy-sphere rows at `N_orb=6,7,8` may be compared with the project's current `Lambda=19` SO(5) DQCP `vst` mixed-correlator extremal-functional spectrum.

The unit of fuzzy evidence is one finite-size level, not an inferred infinite-volume operator. The unit of bootstrap evidence is one raw extremal-functional root, not an operator name inferred from a nearby scaling dimension. The comparison may generate candidate relations and diagnostics; it must not promote a K-supported level to a confirmed CFT primary or identify a bootstrap root from nearest `Delta` alone.

The following invariants are mandatory:

1. Preserve every fuzzy level and every bootstrap root with its raw source identity. Never deduplicate equal or nearly equal dimensions.
2. Preserve fuzzy paper classification (`D` or `U`) separately from K evidence. K support does not rewrite the paper label.
3. Preserve all roots in a multi-root sector. A selected diagnostic-nearest root is not an operator assignment.
4. Match sectors only through canonical SO(5) representation and integer spin. There is no fallback across representation or spin.
5. Apply the current comparison-scope parity rule exactly: fuzzy exchanged levels must have `parity=+`. Retain `parity=-` rows in the base table with an explicit out-of-scope disposition.
6. Exclude imposed-gap/unitarity-boundary roots from comparison edges, except separately declared protected operators. Retain the excluded raw rows in the bootstrap base table.
7. Treat `Lambda=19` rank-one diagnostics as unavailable. Do not transfer a warning or a pass state from `Lambda=15` or from an older plot.
8. Do not import `Lambda=23` O(5) vector/Wilson--Fisher data into this DQCP comparison.

## 2. Authoritative source hierarchy

Paths and hashes below identify the inspected local snapshots. A changed hash requires a new manifest entry and a contract-version or data-version bump; it must not silently replace the listed snapshot.

| Priority | Source ID | Role | Rows | SHA256 | Authority note |
|---:|---|---|---:|---|---|
| 1 | `fuzzy_k_full_20260902` | Complete K-classification evidence | 171 | `1C74557B9A2C7F126F154B26517ECB4BDD6D2AEEA5586D928BBB92876AE78903` | `dqcp_k_projection/results/dqcp_k_retest_queue_classified_n6_n8.csv`; authoritative for K class, confidence, projector weights, closure, and cutoff sensitivity. |
| 1 | `bootstrap_l19_raw_20260827` | Raw `Lambda=19` EFM spectrum | 57 | `86636ED2DFF06B7B1C5B73F85BAA2BB9BA7B6700B62C90A5AD5203A6E50EAB12` | `C:/Users/researcher\Documents\SO5DQCP\figure_work\dqcp_vst_lambda19_spectrum_raw.csv`; authoritative local numeric root snapshot. Preserve its raw key. |
| 1 | `bootstrap_l19_filtered_20260827` | Comparison-ready non-boundary roots plus protected current | 43 | `785D420B3F73CBA19A79DED633BBA8FFA570B5492E9CB0512DB33FC48EFC0130` | `C:/Users/researcher\Documents\SO5DQCP\figure_work\dqcp_lambda19_ope_weights.csv`; canonical filtered comparison source. |
| 2 | `bootstrap_prepare_20260827` | Filtering, public-representation mapping, `lambda_eff`, declared-pair and stability rules | n/a | `26BF0B39391404F75AF36548765D09877D708982765DC84E39B5EC6F9EE08490` | `C:/Users/researcher\Documents\SO5DQCP\figure_work\prepare_lambda19_comparison.py`. |
| 2 | `fuzzy_atlas_20260901` | Raw spectrum source row, exact sector, ordinal track hint, historical transfer metadata | 641 | `809435FEAD6533F72248E98CE9A5C0B482D4B5FB48D9F9A232EFD115F2339F24` | `dqcp_analysis/results/so5_ffk_atlas/spectrum_levels.csv`; `cross_n_track_id` is a provisional ordinal hint, not a proven state trajectory. |
| 2 | `vst_crossing_source_v2` | Meaning of channel labels | n/a | `089F69CA6B1DBBDB42FFDB7F6F6DBC71C1A670B8866C9CE4AC3F3D2696E903BC` | `C:/Users/researcher\Documents\SO5DQCP\tmp\pdfs\arxiv-2310.08343v2-source\O5_vst_crossingvec.m`; documents the channel suffix `+/-1` as even/odd **spin** selection. |
| 3 | `fuzzy_k_new_view_20260902` | Exact 49-row selection view | 49 | `A0E4CE3E1527463AEC906BFC44384F1A5BC37DB31A30B0EECDB94F385DDBAB2F` | `dqcp_analysis/results/new_k_primary_candidates_n6_n8.csv`; use as scope input, then enrich by exact ID joins to priorities 1--2. |
| 3 | `bootstrap_l19_project_mirror` | Workspace five-column root mirror | 43 | `FABD1F376A54EFF5784CBC997562B856B860C75D248079BEEA17F9B9327241F1` | `dqcp_analysis/reference/bootstrap_lambda19_roots.csv`; verified as the first five columns of the 43-row filtered source, apart from trailing-file formatting. |
| 3 | `bootstrap_l19_parameters` | DQCP center and OPE-ratio parameters | 7 | `B5D4945EFB067EB95B388B3D1C9625ECCDCA85F947E38EE19D0A8005632D67DF` | `dqcp_analysis/reference/bootstrap_lambda19_parameters.csv`. |
| 3 | `bootstrap_declared_pairs` | Previously declared N=10 fuzzy/bootstrap relations | 13 | `631A559184A5F09B282BF2B29B7C8117A85B1444BA93A7784565D38CF0572747` | `dqcp_analysis/reference/bootstrap_fuzzy_declared_pairs.csv`; declarations are not automatically inherited by a finite-N row through energy proximity. |
| 3 | `bootstrap_uplus_hypotheses` | Earlier exploratory `U+` proximity rows | 10 | `68A7CAF8C798DB9621879FD9D49A0034834DC0E4025A04AADDBC0A27EEF9E2DD` | `dqcp_analysis/reference/bootstrap_fuzzy_unclassified_hypotheses.csv`; hypothesis-only, with the inherited 5% display band. |
| 3 | `fuzzy_n10_table_vi` | Published N=10 catalogue and P/D/U labels | 129 | `3489BC1C137DA1AFD584E92FB0C14157C10A48EE27F0711D962690EDECAEA4C7` | `dqcp_analysis/reference/fuzzy_norb10_full_spectrum.csv`. |

The current DQCP `Lambda=19` center is

```text
Delta_v = 0.607015798837
Delta_s = 2.239522314100
Delta_t = 1.446439376570
```

These values and the 43 filtered roots define the current bootstrap authority. `dqcp_vst_higher_spectrum_roots.csv` is an older `Lambda=15` plot table and is not a substitute. Files under `review_skydive_20260831` containing `Lambda=23` belong to a different O(5) vector/Wilson--Fisher workstream and are prohibited inputs.

The raw `Lambda=19` export is the highest local numerical root snapshot available. The originating notebook/checkpoint and a run-configuration manifest are not present in the inspected comparison directory; this missing upstream run ID must be recorded as `upstream_run_id=unresolved_local_export` rather than invented.

## 3. Canonical domains and representation mapping

Canonical representations are strings, not integers, so `35prime` remains distinct from `35`.

| Raw bootstrap representation | Canonical public representation |
|---|---|
| `S` | `1` |
| `V` | `5` |
| `A` | `10` |
| `T` | `14` |
| `50` | `30` |
| `64` | `35` |
| `S84` | `35prime` |
| `S105` | `55` |
| `175` | `81` |

The auxiliary raw representation `V$theta` is not an exchanged-operator sector and is retained with `comparison_eligible=false`.

Canonical field rules are:

- `norb`, `spin`, `rule_index`, `root_index`, `source_row`, and ordinals: integer.
- `parity`: one of `+`, `-`, or `unavailable`.
- `delta` and K diagnostics: parse as finite decimals while retaining the original text field.
- SO(5) representation: canonical string from the table above; no Casimir-based fuzzy fallback is allowed in the comparison join because the 49-row view already carries resolved representations.
- Bootstrap `channel` suffix `+1/-1`: store as `spin_selection`, not as spacetime parity.

## 4. Stable identities and exact joins

### 4.1 Fuzzy-level identity

The stable fuzzy key is

```text
(fuzzy_source_snapshot_id, norb, record_id)
```

Within the current snapshot, `(norb, record_id)` must be unique. Enrich the 49-row view in this order:

1. Exact join to the 171-row K table on `(norb, record_id)`.
2. Exact join to the atlas on `(norb, record_id)` for `source_file`, `source_row`, exact sector, ordinal, and `cross_n_track_id`.
3. Optional source-spectrum lookup only by the atlas pair `(source_file, source_row)`.

At steps 1--2, audit equality of canonical representation, spin, parity, and `Delta`. Numeric equality tolerance for the audit is `5e-12`; a mismatch is a failed validation, not a reason to rematch by dimension. There is no dimension-only fuzzy fallback.

### 4.2 Raw bootstrap-root identity

The stable raw key is

```text
(bootstrap_source_snapshot_id, rule_index, raw_representation, spin, root_index)
```

This key is preserved even if two roots have equal dimensions. `ope_dim` is the number of components in the root's OPE vector; it is not operator multiplicity.

Link the 43-row filtered export back to the 57-row raw export in this order:

1. Exact `(internal_representation, spin, original delta text)` after applying the producer's representation map.
2. If formatting differs, a unique numeric match with the same internal representation and spin and `abs(delta_raw-delta_filtered) <= 5e-12`.
3. Special protected-current declaration: filtered `A_protected_current`, spin 1, `Delta=2` maps to the raw `A`, spin 1, `Delta=2` row.

If step 2 has zero or multiple candidates, retain the filtered row with `raw_root_link_status=unresolved` and fail the provenance quality gate. Never select the closest dimension from a different raw root.

The workspace mirror joins to the filtered export by all five mirror fields. Its loss of `rule_index`, `root_index`, full OPE vector, and channel means it cannot be the sole source for a non-lossy result.

## 5. Bootstrap root status and exclusions

Ingest all 57 raw rows before filtering. Materialize at least these status fields:

```text
raw_row_status
boundary_status
boundary_rule_source
protected_status
rank_one_status
comparison_eligible
exclusion_reason
```

The producer's `BOUNDARY_ROOTS` list is authoritative for this snapshot. Rows identified by it receive `boundary_status=producer_boundary_or_imposed_gap` and are ineligible, except:

- the SO(5) current `(A, spin=1, Delta=2)`, reintroduced as a declared protected operator;
- the stress tensor `(S, spin=2, Delta=3)`, deliberately retained by the producer as a protected operator.

The `V$theta`, `Delta=0` row receives `raw_row_status=objective_auxiliary` and is ineligible.

For every `Lambda=19` root set

```text
rank_one_status = diagnostic_unavailable
```

unless a future, same-run diagnostic file is added to the manifest. This is neither `warning` nor `pass`. The old `(10, spin=1)` plot warning was an erroneous transfer from an earlier `Lambda=15` workflow. A future explicit same-run `rank_one_warning` would make the affected root ineligible for selected assignments but would not delete it from the root or edge tables.

## 6. Parity contract

The fuzzy parity is spacetime parity inherited from the finite-size particle-hole/improper-O(3) symmetry convention. The bootstrap root export has no spacetime-parity column. The crossing-source comment explicitly states that the channel suffix `+/-1` selects even/odd spin, so it must not be copied into `bootstrap_parity`.

For contract v1 the comparison scope nevertheless uses the established hard fuzzy filter:

```text
fuzzy parity = +  -> parity_scope_status = in_scope
fuzzy parity = -  -> parity_scope_status = out_of_scope_odd_fuzzy_exchange
bootstrap parity  -> unavailable
```

This is a fuzzy-side scope rule for the present scalar `vst` OPE comparison, not a measured property of an individual EFM root. All 49 fuzzy rows remain in `fuzzy_level`; only the 24 `P=+` rows may generate bootstrap comparison edges. The 25 `P=-` rows must appear in a disposition output and must not be silently dropped.

Among the 24 in-scope rows, 7 retain historical paper label `D` and 17 retain `U`. All 24 remain `finite_N_K_supported_candidate`; neither group is a confirmed infinite-volume primary set.

## 7. Non-lossy logical schema

The implementation may use CSV, Parquet, or a relational database, but it must preserve the following normalized tables. A single flattened “best match per fuzzy row” file is not sufficient.

### 7.1 `source_manifest`

Required columns:

```text
source_snapshot_id, source_role, absolute_path, sha256, bytes, data_rows,
schema_header, last_write_time, producer_path, upstream_run_id, authority_rank,
contract_version, note
```

### 7.2 `fuzzy_level`

One row per finite-size level, including all 49 scope rows. Required column groups:

```text
identity: fuzzy_level_id, fuzzy_source_snapshot_id, norb, record_id
raw provenance: source_file, source_row, exact_symmetry_sector, normalization
quantum numbers: so5_rep_raw, so5_rep_canonical, spin, fuzzy_parity
energy: delta_text, delta
historical evidence: paper_classification, operator_name, family_id,
                     classification_layer, table_vi_row
K evidence: dqcp_k_channel_id, dqcp_k_evidence_classification,
            dqcp_k_confidence, dqcp_k_evidence_reason, raw_k2_expectation,
            primary_weight_t0p10, primary_weight_t0p25, primary_weight_t0p50,
            nearest_mode_k2, nearest_mode_weight, threshold_gap_t0p25,
            source_queue_closure_margin, target_queue_closure_margin,
            cutoff_sensitivity_status, cutoff_primary_weight_difference,
            cutoff_raw_k2_relative_difference, k2_convention
tracking hints: channel_ordinal, cross_n_track_id, cross_n_max_step,
                trajectory_hint_status
comparison disposition: parity_scope_status, sector_availability,
                        candidate_truth_status, exclusion_reason
```

For the 49 rows, `candidate_truth_status` is always `finite_N_K_supported_candidate`. The historical label produces a separate `candidate_origin` value, `K_supported_from_D` or `K_supported_from_U`.

### 7.3 `bootstrap_root`

One row per raw root, with filtered/protected status added rather than replacing raw data:

```text
bootstrap_root_id, bootstrap_source_snapshot_id, rule_index,
raw_representation, canonical_representation, spin, root_index,
delta_text, delta, ope_dim, ope_vector_text, lambda_eff, channel_text,
spin_selection, raw_row_status, boundary_status, protected_status,
rank_one_status, filtered_export_row, filtered_export_status,
comparison_eligible, exclusion_reason
```

Compute `lambda_eff = sqrt(sum_i lambda_i^2)` from parsed OPE-vector components and retain both the vector and norm. Do not use `ope_dim` or `lambda_eff` to collapse roots.

### 7.4 `trajectory_hypothesis` and `trajectory_membership`

Finite-N grouping is a separate hypothesis layer:

```text
trajectory_hypothesis:
  trajectory_id, sector_rep, sector_spin, sector_parity, method,
  status, sizes_present, ambiguity_reason, note

trajectory_membership:
  trajectory_id, fuzzy_level_id, norb, membership_basis,
  membership_rank, membership_status
```

No fuzzy row is removed after trajectory grouping. A trajectory links rows; it does not replace them.

### 7.5 `comparison_edge`

One row for every in-scope fuzzy-level/root co-sector relation after root exclusions:

```text
edge_id, fuzzy_level_id, bootstrap_root_id,
canonical_representation, spin, fuzzy_parity, bootstrap_parity_status,
delta_fuzzy, delta_bootstrap, delta_difference,
residual_pct, symmetric_residual_pct,
abs_residual_rank_for_fuzzy, closest_fuzzy_rank_for_root,
within_inherited_5pct_band, declared_pair_id, declared_pair_basis,
assignment_tier, assignment_status, diagnostic_nearest,
ambiguity_group_id, comparison_eligible, note
```

The schema is many-to-many. Multiple fuzzy rows may point diagnostically to one root, and each fuzzy row retains all co-sector roots.

## 8. Finite-N trajectory policy

The default v1 analysis unit is the individual finite-N row. This avoids manufacturing a continuum trajectory from energy proximity.

An optional provisional trajectory may be materialized only from an exact common atlas `cross_n_track_id`, which is defined by `(representation, spin, parity, within-sector energy ordinal)`. It must use

```text
method = atlas_ordinal_hint
status = provisional_not_state_fingerprint
```

and may not be called a confirmed operator trajectory. The grouping is downgraded to `ambiguous` if any of the following occurs:

- a size has more than one plausible membership row;
- the sector count or ordinal ordering changes in the relevant window;
- a required atlas row or exact ID join is missing;
- another available state fingerprint contradicts the ordinal hint.

A singleton remains `trajectory_status=singleton`. `cross_n_max_step` and energy smoothness are diagnostics only; they cannot create or repair a trajectory. No continuum extrapolation is authorized by this contract version.

## 9. Sector join, assignments, and ambiguity

### 9.1 Candidate-edge generation

For each `P=+` fuzzy level, find all eligible bootstrap roots satisfying exactly

```text
fuzzy.so5_rep_canonical = bootstrap.canonical_representation
fuzzy.spin              = bootstrap.spin
```

Do not use `Delta` in the join. If there are no roots, set `sector_availability=no_lambda19_root` and emit a disposition row. In the current snapshot, the five in-scope representation-81 spin-2/spin-3 rows have no `Lambda=19` root; representation 81 is present only at spin 1.

### 9.2 Assignment tiers

Apply the following tiers in order:

1. `declared_exact`: an explicit `pair_id` or protected/external identity maps the fuzzy family/track to a specific bootstrap branch, and that declaration can be joined without dimension proximity.
2. `unique_eligible_root_in_sector`: exactly one eligible root exists in the sector. This is a unique sector-level candidate, not proof of operator identity.
3. `multi_root_unassigned`: retain every co-sector edge. Do not choose an operator assignment.

The N=10 declared-pair table is not automatically transferred to N=6--8 by a similar `Delta` or by the provisional energy ordinal. Activating a declared pair for a new finite-N level requires an explicit family/track-to-`pair_id` mapping with provenance. Historical `D`/`U`, `family_id`, and atlas ordinals may be reported as hints but cannot by themselves activate tier 1.

If a plot or compact audit needs one diagnostic connector in tier 3, define `diagnostic_nearest=true` for the minimum `abs(residual_pct)`. This field is presentation-only. If two roots tie within `1e-12` in absolute residual, mark the group ambiguous and choose the smallest raw root key `(rule_index, raw_representation, spin, root_index)` only for deterministic rendering. Both/all tied edges remain in the data.

No one-to-one or bipartite forced assignment is performed in v1. In particular, a root may be diagnostic-nearest for multiple fuzzy levels, reproducing the earlier `closest_for_root`/additional-hypothesis distinction without discarding multiplicity.

## 10. Residuals, proximity, and outlier language

For every edge compute

```text
delta_difference       = delta_bootstrap - delta_fuzzy
residual_pct           = 100 * (delta_bootstrap / delta_fuzzy - 1)
symmetric_residual_pct = 200 * (delta_bootstrap - delta_fuzzy)
                         / (abs(delta_bootstrap) + abs(delta_fuzzy))
```

The inherited exploratory display band is

```text
within_inherited_5pct_band = abs(residual_pct) <= 5
```

This 5% band preserves comparability with the existing `U+` hypothesis export. It is not a likelihood, uncertainty interval, primary classifier, or assignment gate. Rows outside the band receive `proximity_review_status=outside_inherited_5pct_band`, not “false operator” or “statistical outlier.” A scientific outlier threshold remains undefined because the finite-size levels and EFM roots have no common error model and no continuum trajectory fit is authorized in v1.

The following N=8 diagnostic-nearest values are regression fixtures for the residual convention, not new identifications:

| Fuzzy sector and `Delta` | Diagnostic bootstrap `Delta` | `residual_pct` |
|---|---:|---:|
| `(10, 1)`, 4.53892732490511 | 4.481034379230 | -1.275476% |
| `(35, 1)`, 4.861442068419116 | 4.838789269308 | -0.465969% |
| `(35prime, 0)`, 4.920639118869304 | 4.684944804930 | -4.789913% |
| `(35, 3)`, 5.302803948002968 | 5.108849590438 | -3.657581% |
| `(5, 3)`, 5.487200455820223 | 4.679575599703 | -14.718341% |

## 11. Lambda-evolution metadata

`Lambda=15` and `Lambda=19` raw exports are locally available, along with producer-generated ordered stability tables:

- `dqcp_vst_lambda15_spectrum_raw.csv`, 56 rows, SHA256 `5C30C560700797F03EFEA2AF273F7AA0D41C2DC3F5E197B2C001D86D62AC2878`;
- `dqcp_lambda15_lambda19_spectrum_pairs.csv`, 44 rows, SHA256 `EEBFD0C916D370CE9AD0A5DBD430F89181504645BB57CF485509E562C442BAB4`;
- `dqcp_lambda15_lambda19_unmatched_roots.csv`, 3 rows, SHA256 `60FC66C3A24C2996D1D44842940833A4AE63E5BAECD926220629CF47320C4012`.

Attach Lambda stability only by exact `Lambda=19` root identity through `(internal_representation, spin, branch_index after the same boundary filter)` and the exact Lambda19 dimension audit. The producer pairing rule is `ordered_after_boundary_filter`; do not rebuild it with cross-cutoff nearest-dimension matching. Store `lambda_evolution_status` as `paired`, `lambda19_only`, `protected`, `external`, or `unavailable`.

`Lambda=23` data are not an allowed evolution point for this contract because the inspected files belong to a different O(5) vector/Wilson--Fisher analysis and have not been shown to share the DQCP `vst` scan, gaps, center, and normalization.

## 12. Deterministic output ordering

Sort base and edge outputs with stable keys:

```text
fuzzy_level:
  (norb, canonical_representation_order, spin, parity_order, delta, record_id)

bootstrap_root:
  (canonical_representation_order, spin, delta,
   rule_index, raw_representation, root_index)

comparison_edge:
  (fuzzy_level_id, assignment_tier_order,
   abs(residual_pct), bootstrap_root_id)
```

Use representation order

```text
1, 5, 10, 14, 30, 35, 35prime, 55, 81, 91, other
```

and parity order `+, -, unavailable`. Ordering is presentation metadata; it never merges records.

## 13. Required validation gates

An implementation conforming to this contract must fail closed if any hard gate fails.

1. The 49-row scope view contains exactly 49 unique `(norb, record_id)` rows: 24 `P=+` and 25 `P=-`.
2. The `P=+` subset contains 7 historical `D` and 17 historical `U` rows.
3. All 49 rows join uniquely to the full K table and atlas by exact ID, with representation/spin/parity equality and `Delta` agreement within `5e-12`.
4. The raw bootstrap snapshot has 57 rows with unique raw keys. No dimension deduplication occurs.
5. The filtered bootstrap snapshot has 43 rows and links uniquely to raw roots, including the explicit protected-current rule.
6. The workspace root mirror is fieldwise equal to the first five filtered columns after normal parsing.
7. Canonical representation mapping is total for all comparison-eligible filtered rows.
8. Every raw boundary/objective row is retained but has `comparison_eligible=false`; protected current/stress exceptions are explicit.
9. Every Lambda19 root has `rank_one_status=diagnostic_unavailable` unless a same-run manifest source is added.
10. No fuzzy `P=-` row produces a comparison edge.
11. Every edge has exact representation and spin agreement; no edge exists in representation-81 spin 2 or 3 for the current root snapshot.
12. Multi-root sectors retain all roots. `diagnostic_nearest` is at most one per fuzzy row except a declared numerical tie, which must be recorded as ambiguous.
13. The five N=8 regression residuals in section 10 reproduce within `5e-6` percentage points.
14. No input path or source ID contains an authorized `Lambda=23` comparison source.

## 14. Minimum deliverables for the later implementation

The full analysis should produce, without overwriting the source files:

1. a source manifest;
2. the enriched 49-row fuzzy base table;
3. the 57-row raw bootstrap-root table with filtering status;
4. the many-to-many comparison-edge table;
5. a disposition table for `P=-`, unavailable-sector, unresolved-provenance, and excluded-root cases;
6. an optional provisional trajectory and membership pair of tables;
7. a compact summary that separates declared, unique-sector, multi-root unresolved, diagnostic-nearest, and unavailable cases;
8. a validation report listing every gate above and its evidence.

Any plot must visually distinguish at least: confirmed external/protected or previously declared relations; finite-N K-supported `D` candidates; finite-N K-supported `U` candidates; diagnostic-only proximity relations; unavailable sectors; and excluded raw roots. A legend must state that K-supported levels are candidates rather than confirmed infinite-volume primaries.

## 15. Explicitly unresolved cases

- The original `Lambda=19` notebook/checkpoint/run ID that produced the raw CSV is not present in the inspected source directory.
- Bootstrap spacetime parity is not exported per root. Contract v1 therefore uses a hard fuzzy `P=+` scope filter and stores bootstrap parity as unavailable.
- Cross-N level identity is not established by state fingerprints. Atlas ordinal tracks remain provisional.
- No common statistical/systematic error model supports scientific outlier significance; 5% is only the inherited descriptive display band.
- Representation-81 spin-2/spin-3 K-supported rows have no root in the current Lambda19 export.
- Lambda evolution beyond the matched Lambda15/Lambda19 DQCP exports is unavailable in-scope; Lambda23 O(5) data are excluded.
- Multi-root sectors without explicit branch declarations remain unassigned. Diagnostic-nearest roots may be shown but are not operator identities.

## 16. Change control

Changes to parity scope, source hierarchy, boundary exclusions, raw-root identity, trajectory grouping, assignment tiers, or the interpretation of the 5% band require a contract minor/major version bump and a regenerated source manifest. Changes that only add derived display columns may use a patch version if all invariants and validation gates remain unchanged.

