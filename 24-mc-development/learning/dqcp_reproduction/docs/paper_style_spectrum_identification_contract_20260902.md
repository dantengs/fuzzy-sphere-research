# Paper-style N=8 spectrum identification contract

Contract ID: `dqcp-paper-style-spectrum-identification/v1.0.0`  
Date: 2026-09-02  
Project-state input: `dqcp-paper-style-identification-v1`  
Status: classification and table contract only; no renderer or final table is authorized by this document.

## 1. Purpose and scientific boundary

This contract defines a deterministic, provenance-preserving update of the Appendix Table-VI-style spectrum at `N_orb=8`. It copies the paper's visual vocabulary (spin, parity, SO(5) representation, `Delta`, primary/descendant marker, representation rules and multiplet-like bands) without copying the paper's greedy primary-identification assumption.

The output is a finite-`N` identification table, not an infinite-volume CFT operator spectrum. In particular:

1. `K_primary_subspace_supported` means a finite-`N` primary **candidate**, never a confirmed CFT primary.
2. `K_descendant_dominated` identifies descendant-dominated weight but does not, by itself, identify the parent tower.
3. Energy proximity never creates a primary, parent, tower, cross-`N` trajectory, bootstrap match, group or separator.
4. Historical Table-VI transfer labels remain separate fields and are never overwritten.
5. Bootstrap information is optional, diagnostic and non-identifying.

## 2. Frozen source snapshots and authority

| Priority | Source role | Rows | SHA256 | Path / note |
|---:|---|---:|---|---|
| 1 | N=6--8 atlas and historical transfer | 641 | `809435FEAD6533F72248E98CE9A5C0B482D4B5FB48D9F9A232EFD115F2339F24` | `dqcp_analysis/results/so5_ffk_atlas/spectrum_levels.csv`; contains 180 N=8 rows. |
| 1 | Complete K retest evidence | 171 | `1C74557B9A2C7F126F154B26517ECB4BDD6D2AEEA5586D928BBB92876AE78903` | `dqcp_k_projection/results/dqcp_k_retest_queue_classified_n6_n8.csv`; contains 52 N=8 rows. |
| 1 | Specialized primary novelty audit | 8 | `C2317DF72F3315F13CBD1EA02FF752F9C1C9108E4749AE090C082ECE30707E15` | `dqcp_k_projection/results/primary_novelty_audit.csv`; contains two exact N=8 legacy-primary confirmations. |
| 2 | Bootstrap per-level diagnostic summary | 49 | `F7F3666DE5CD6507306D032F82024818D2C6720ABE718EC3270246CE0EBCACE5` | `dqcp_analysis/results/bootstrap_new_spectrum_compare/all_level_summary.csv`; 15 N=8 K-primary candidates. |
| 2 | Non-lossy bootstrap comparison edges | 49 | `B33D0F3C3678180E440B510DCF3617757EFF19B0BE91837C797AB8F4A0B41610` | `dqcp_analysis/results/bootstrap_new_spectrum_compare/candidate_edges_full.csv`; 12 N=8 edges. |
| 3 | Published table layout and caption | n/a | `36A48F1107D997F02CB9D8D4C0A25B92575259C70B2131CAF83609A73DFBD5C9` | `paper_reader/source/paper_round_1_0929_clean.tex`, full-spectrum table beginning near line 646. |

The atlas is authoritative for the level identity and raw `Delta`; the K table is authoritative for K evidence; the novelty audit may confirm only the explicitly linked legacy-P row. Bootstrap files cannot change the identification label.

## 3. Stable identity and exact joins

The canonical level key is `(norb, record_id)`. The N=8 machine inventory must contain exactly one row for every atlas key with `norb=8`.

- Join K evidence on exact `(norb, record_id)`. Require exact representation, spin, parity and historical classification equality, and `abs(atlas.delta-k.delta) <= 5e-12`. There is no `Delta`-only fallback.
- Join novelty evidence on exact `(norb, legacy_atlas_record)`. Require representation, spin, parity and `legacy_label` equality. Keep `projected_delta` separate from the atlas `delta`; they are not required to be equal because the novelty value is projected.
- Join the bootstrap summary on exact `(norb, record_id)`, retaining its `fuzzy_level_id`. Join bootstrap edges only through that exact `fuzzy_level_id`.
- Equal or near-equal dimensions never deduplicate rows.

Any missing, duplicate or mismatched required join sets `validation_status=failed` and withholds the affected row from rendering. It must not trigger a nearest-energy rematch.

## 4. Inventory and paper-style selection

Two scopes are mandatory:

1. `machine_inventory_included=true` for **all 180 N=8 atlas rows**. This is the lossless classification output.
2. `paper_view_included=true` exactly when integer `spin <= 3` and parsed full-precision `delta < 5.5`. This reproduces the published caption's low-lying window and contains **97 rows**.

The other 83 inventory rows remain machine-readable. Their mutually exclusive `paper_view_exclusion_reason` counts are:

| Reason | Count |
|---|---:|
| `spin_above_3` with `delta < 5.5` | 44 |
| `delta_not_below_5p5` with `spin <= 3` | 22 |
| `spin_above_3_and_delta_not_below_5p5` | 17 |

All 52 N=8 K-evaluated rows are inside the 97-row paper view. Changing either cutoff is a contract minor-version change, not a renderer option.

## 5. Machine row schema

The future machine table, provisionally named `paper_style_spectrum_levels_n8.csv`, has one row per N=8 atlas level and at least the following column groups.

```text
contract/provenance:
  contract_id, contract_version, atlas_snapshot_id, k_snapshot_id,
  novelty_snapshot_id, bootstrap_snapshot_id, validation_status

identity/source:
  level_id, norb, record_id, dataset_scope, source_file, source_row,
  exact_symmetry_sector, normalization

raw level:
  delta_text, delta, energy_text, energy, spin, parity,
  so5_rep_raw, so5_rep_canonical, c2

historical paper layer (never overwritten):
  paper_classification, operator_name, family_id, parent_track_id,
  parent_operator, descendant_level, descendant_gap, conformal_residual,
  table_vi_row, classification_layer, classification_confidence,
  dqcp_k_status, channel_ordinal, cross_n_track_id, cross_n_max_step,
  atlas_note

selection:
  machine_inventory_included, paper_view_included,
  paper_view_exclusion_reason

derived identification:
  identification_code, render_label, identification_basis,
  evidence_conflict_status, changed_from_paper_label,
  finite_n_caveat, classification_rule_id

grouping/render metadata:
  display_rep_order, display_group_id, display_group_status,
  tower_root_record_id, tower_assignment_status, tower_unresolved,
  display_group_anchor_delta, display_member_order, separator_after

optional bootstrap diagnostic:
  bootstrap_diagnostic_applicable, parity_scope_status,
  bootstrap_parity_status, sector_availability, bootstrap_edge_count,
  bootstrap_assignment_tier, bootstrap_assignment_status,
  diagnostic_nearest_only, diagnostic_bootstrap_root_id,
  diagnostic_delta_bootstrap, diagnostic_residual_pct,
  diagnostic_rank_one_status, diagnostic_lambda_evolution_status,
  bootstrap_identity_status
```

For every exact K join, preserve **all source K columns**, without rounding or semantic replacement, using `k_raw_` prefixes for duplicate names:

```text
norb, record_id, delta, so5_rep, spin, parity, paper_classification,
operator_name, family_id, conformal_residual, nearest_same_sector_gap,
cross_n_max_step, k_retest_priority, k_retest_score, k_retest_reason,
recommended_dqcp_k_window, note, dqcp_k_channel_id,
dqcp_k_evidence_classification, dqcp_k_confidence,
dqcp_k_evidence_reason, raw_k2_expectation, primary_weight_t0p10,
primary_weight_t0p25, primary_weight_t0p50, nearest_mode_k2,
nearest_mode_weight, source_queue_closure_margin,
target_queue_closure_margin, threshold_gap_t0p25,
cutoff_sensitivity_status, cutoff_primary_weight_difference,
cutoff_raw_k2_relative_difference, k2_convention
```

For a non-evaluated row these fields are null and `k_join_status=not_evaluated`; they must not be filled from the atlas queue annotation. Preserve every joined novelty-audit field with `novelty_` prefixes as well.

## 6. Evidence hierarchy and exact classification map

Apply rules in the stated order. `P` is deliberately difficult to obtain.

### 6.1 Identity and protected anchors

An anchor requires all applicable atlas declarations: `classification_confidence=protected_anchor`, `dqcp_k_status` containing `protected_or_identity_anchor`, and historical class `I` or `P`. A K row on an anchor is a hard conflict in v1.

- Historical `I` anchor -> `I`.
- Historical `P` anchor -> `P`.

The frozen N=8 snapshot must yield exactly three anchors: identity `n8_level_0001`, current `n8_level_0005`, and stress tensor `n8_level_0012`.

### 6.2 K-evaluated non-anchor rows

| K evidence state | Historical `P` | Historical `D` | Historical `U` | Historical `I` |
|---|---|---|---|---|
| `K_primary_subspace_supported` | `P` (independently K-confirmed legacy P) | `P_K` | `P_K` | hard conflict |
| `K_descendant_dominated` | `D` and record a historical conflict | `D` | `D` | hard conflict |
| `K_mixed_or_threshold_indeterminate` | `?` | `?` | `?` | hard conflict |
| `K_cutoff_sensitive_indeterminate` | `?` | `?` | `?` | hard conflict |
| null/unknown K state on a joined row | withhold `!` | withhold `!` | withhold `!` | hard conflict |

`P_K` is the machine code for a newly K-supported primary candidate. It must not be collapsed to unqualified `P`.

### 6.3 Non-K rows and novelty confirmation

Only `novelty_status=legacy_primary_confirmed_not_new`, joined by exact `legacy_atlas_record`, may confirm a non-K legacy primary. It must also have `legacy_label=P` and matching quantum numbers.

- Matching historical `P` -> `P`.
- Matching historical `D`, `U` or `I` -> hard conflict; the novelty audit cannot promote it.
- If a future row has both K and novelty evidence, K controls. The novelty result may confirm only a compatible `K_primary_subspace_supported` state; any descendant/mixed/cutoff conflict becomes `?` with `evidence_conflict_status=conflicting_explicit_evidence`.

The frozen N=8 snapshot has two such confirmations: `n8_level_0056` and `n8_level_0057`.

### 6.4 Historical fallback

For a valid non-anchor row with neither K nor qualifying novelty evidence:

| Historical paper class | Identification code |
|---|---|
| `P` | `P_old` |
| `D` | `D_old` |
| `U` | `U` |
| `I` or any other value | withhold `!` |

Bootstrap matches, `Delta` proximity, channel ordinal, `cross_n_track_id`, family metadata and operator names never alter this map.

## 7. Expected N=8 counts and state delta

The K census must reproduce 52 evaluated N=8 rows:

| Historical class | `K_primary_subspace_supported` | `K_descendant_dominated` | mixed | cutoff-sensitive |
|---|---:|---:|---:|---:|
| `P` | 0 | 0 | 1 | 0 |
| `D` | 5 | 24 | 3 | 0 |
| `U` | 10 | 6 | 3 | 0 |
| **Total** | **15** | **30** | **7** | **0** |

Applying section 6 gives the following regression census:

| Identification code | All-180 inventory | 97-row paper view |
|---|---:|---:|
| `I` | 1 | 1 |
| `P` | 4 | 4 |
| `P_K` | 15 | 15 |
| `D` | 30 | 30 |
| `?` | 7 | 7 |
| `P_old` | 17 | 17 |
| `D_old` | 23 | 23 |
| `U` | 83 | 0 |
| **Total** | **180** | **97** |

The full state-delta matrix is:

| Historical class | New disposition |
|---|---|
| `I: 1` | `I: 1` |
| `P: 22` | protected `P: 2`; novelty-confirmed `P: 2`; mixed `?: 1`; untested `P_old: 17` |
| `D: 55` | `P_K: 5`; K-supported `D: 24`; mixed `?: 3`; `D_old: 23` |
| `U: 102` | `P_K: 10`; K-supported `D: 6`; mixed `?: 3`; untested `U: 83` |

Thus the new evidence supports 15 candidate promotions, not 15 unqualified primaries. Six old-U rows become descendant-dominated, and the one evaluated old-P risk row becomes `?` rather than `P`.

## 8. Grouping, ordering and separators

### 8.1 Representation order

Use the published table's order:

```text
1, 5, 10, 14, 35, 35prime, 30, 81, 55, 91, other
```

`35prime` is a string distinct from `35`. Unknown representations sort after `91` by canonical string. A heavy representation boundary is permitted only when this key changes.

### 8.2 Evidence-based family bands

An atlas family band may be constructed only if it has exactly one explicit root row and every member satisfies all of:

1. identical nonblank `family_id` and SO(5) representation;
2. member `parent_track_id` equals the root's `cross_n_track_id` exactly;
3. member `parent_operator`/`descendant_level` metadata is present where required;
4. the derived member label is `D` or `D_old`;
5. the root's derived label is `I`, `P` or `P_old`.

Band status is `current_parent_explicit` for root `I/P` and `legacy_parent_provisional` for root `P_old`. A `P_K` row is always a singleton candidate in v1: an old `family_id` inherited while it was called a descendant cannot be repurposed as its new tower. Rows labelled `?` or `U`, descendant-dominated rows without an explicit parent, missing/multiple roots, and inconsistent mappings use `tower_unresolved=true` and are not placed in a multiplet band.

Historical family fields remain present even when not used for display grouping. No family or separator may be inferred from adjacent `Delta` values.

### 8.3 Stable block and member ordering

For each representation:

1. Build valid family bands and singleton groups using section 8.2.
2. Set a band's anchor to its explicit root `delta`; set a singleton's anchor to its own `delta`.
3. Sort groups by `(display_group_anchor_delta, root_or_singleton_record_id)`.
4. Within a valid band put the root first, then members by `(descendant_level as integer, spin, parity_order, delta, record_id)`, with parity order `+, -`.
5. Unresolved singleton rows sort by `(delta, spin, parity_order, record_id)` through their singleton anchors.

This ordering is deterministic but is not evidence of a trajectory.

### 8.4 Separator tokens

- `representation_rule`: heavy/full rule after the last row of a representation.
- `current_family_rule`: short/partial rule after a valid `current_parent_explicit` band.
- `provisional_family_rule`: visually lighter/dashed partial rule after a `legacy_parent_provisional` band.
- `none`: after a singleton or unresolved row unless it is also the representation end.

The renderer may translate these tokens to LaTeX, but it may not insert rules from energy gaps or page layout. A representation rule overrides a family rule at the same position.

## 9. Optional bootstrap diagnostic contract

Bootstrap diagnostics are attached only to exact N=8 rows already present in `all_level_summary.csv`. The frozen snapshot has 15 such rows: eight parity-out-of-scope, two with no Lambda=19 root, four multi-root unresolved, and one unique eligible root sector. The 12 N=8 edges belong to five fuzzy rows and must all be preserved in a companion edge table if bootstrap columns are emitted.

Required rules:

1. Store bootstrap spacetime parity as `unavailable`; never convert the crossing-channel spin-selection suffix into parity.
2. For multi-root sectors, retain every edge. A minimum-residual `diagnostic_nearest` row is presentation-only and `bootstrap_identity_status=not_identified`.
3. Preserve `no_lambda19_root`, `out_of_scope_odd_fuzzy_exchange`, `diagnostic_unavailable` rank-one status and null diagnostic values literally; do not coerce them to zero, false or a match.
4. A unique eligible sector root is a sector-level candidate, not an operator identification.
5. Bootstrap residuals, the inherited 5% band and Lambda-evolution metadata do not affect `identification_code`, grouping or separators.

## 10. Render labels and mandatory legend

| Machine code | Exact compact render label | Meaning |
|---|---|---|
| `I` | `I` | identity |
| `P` | `P` | protected anchor, or legacy P independently confirmed by explicit K/novelty evidence |
| `P_K` | `P*` | finite-N K-primary-subspace-supported candidate promoted from historical D/U |
| `D` | `D` | K-descendant-dominated; parent tower may still be unresolved |
| `?` | `?` | mixed, threshold-indeterminate or cutoff-sensitive; no forced label |
| `P_old` | `P_old` | untested historical/ordinal-transfer primary label |
| `D_old` | `D_old` | untested historical/ordinal-transfer descendant label |
| `U` | `U` | untested/unclassified |
| withheld | `!` | invalid/conflicting row; excluded from the final rendered table |

The rendered caption/legend must state, in substance:

> `P*` denotes a finite-size K-supported primary candidate, not a confirmed infinite-volume CFT primary. `P_old` and `D_old` are transferred historical labels. `?` is indeterminate. `D` does not by itself identify a parent tower. Short bands use only explicit atlas parent/family mappings; bootstrap proximity is diagnostic only.

Rounding `Delta` for display must not change selection, joins or order. Preserve the full-precision value in the machine table.

## 11. Validation gates

The implementation must fail closed if any hard gate fails:

1. Atlas has 641 unique `(norb,record_id)` rows and exactly 180 N=8 rows with historical counts `I=1, P=22, D=55, U=102`.
2. The paper view has exactly 97 rows; its historical counts are `I=1, P=22, D=55, U=19`.
3. K table has 171 unique keys and exactly 52 N=8 keys. Every K key joins uniquely to the atlas with zero representation/spin/parity/class/`Delta` mismatches at `5e-12`.
4. All 52 N=8 K rows are in the paper view and reproduce the K census in section 7.
5. The two N=8 novelty rows join uniquely to `n8_level_0056` and `n8_level_0057` with matching quantum numbers and legacy `P` labels.
6. Exactly three N=8 anchors satisfy section 6.1; no anchor has a K row.
7. The all-180 and paper-view regression counts exactly match section 7; no rendered row has `identification_code=!`.
8. Historical `paper_classification` and every K source field are present unchanged in the machine table.
9. Every displayed family member has an exact, unique parent satisfying section 8.2. No `P_K`, `?` or `U` row is assigned as a descendant of its historical band.
10. Every representation/family separator is generated from an allowed token; no `Delta`-gap separator exists.
11. Bootstrap summary contains exactly the 15 N=8 `P_K` rows; none is missing and none is non-`K_primary_subspace_supported`.
12. If bootstrap diagnostics are emitted, all 12 N=8 edges are preserved: four multi-root rows have all roots, one unique-sector row has one root, two in-scope rows retain `no_lambda19_root`, eight rows retain parity-out-of-scope, and `bootstrap_identity_status` is never confirmed from proximity.
13. Source hashes match section 2. A hash change requires an explicit snapshot and contract/data-version update.

## 12. Explicitly unresolved

- The 15 `P_K` rows have finite-size subspace support only; continuum primary identity is unresolved.
- Newly promoted `P_K` rows have no validated new descendant regrouping in the present sources and therefore remain singleton `tower_unresolved` candidates.
- Six U-to-D rows are descendant-dominated but have no explicit parent mapping; their towers are unresolved.
- `P_old`/`D_old` bands are historical ordinal/family transfers, not newly confirmed state fingerprints.
- The evaluated legacy-P row `n8_level_0055` is mixed and remains `?`; this does not prove the paper assignment wrong.
- Cross-N state identity is not established by wavefunction/state fingerprints.
- Bootstrap root parity is unavailable; multi-root sectors remain unassigned; no bootstrap diagnostic identifies an operator.

## 13. Implementation boundary and change control

This contract authorizes a later builder to create a machine inventory, paper-view table, optional non-lossy bootstrap edge companion and validation report. It does **not** authorize editing a renderer or emitting the final publication table in this task.

Changes to scope, evidence precedence, mapping labels, anchor rules, grouping eligibility, representation order, separator semantics or bootstrap interpretation require a minor/major version bump. Purely cosmetic formatting that preserves every invariant may use a patch bump.
