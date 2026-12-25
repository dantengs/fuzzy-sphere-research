# Table VI spectrum and identity coverage audit

Source: arXiv:2306.16435, Table VI, PDF page 16. The page was rendered and visually inspected. The four column groups contain 33, 33, 33 and 30 entries: **129 rows**, comprising **23 P, 76 D and 30 blank P/D**. One blank is the vacuum, leaving **29 nonvacuum unassigned entries**. Blank cells are retained; they are not filled down or relabeled D.

`audit_table_vi.py` extracts the table directly with pdfplumber, writes the exact inventory, and checks the comparison against local spectrum inputs. All outputs stay in this directory; there are no cluster submissions or diagonalizations.

## Historical N10 coverage

All 129 entries are present in the validated historical N10 physical inventory. Matching uses energy rank within the same SO(5) representation, L and physical parity, followed by a three-decimal rounding check. Every row passes; the maximum absolute difference from the printed paper number is 0.0004996252593. The matched set is exactly the inventory's 129 rows with L<=3 and Delta<=5.5. This includes all 34 paper L3 states, so their absence from the more recent L<=2 extrapolation dataset does not mean they were never calculated.

The inventory and its source manifest establish historical spectrum and KK-diagnostic availability. This audit does not establish that all remote eigenvectors remain available for new matrix-element calculations.

N10's finite-window KK labels are not a replacement for the paper's conformal-multiplet assignments. Among the paper's 23 P entries, 19 have `K_primary_subspace_supported`, two are threshold-sensitive/mixed, one descendant-dominated and one mixed. Among 76 D entries, 12 have primary-subspace support. Thus simply translating every low-K label to a definitive new P/D assignment would contradict the scope of these diagnostics.

## Current N12 coverage

N12 has **108 conditional energy-order counterparts**, with 107 at Delta<=5.5. The remaining saved counterpart is the paper's `(14,L=3,P=-,Delta=5.500)` row, whose N12 pooled-order Delta is 5.525860423. It is saved, not missing; it lies outside the paper's numerical cutoff at N12.

Exactly **21 paper entries have no saved N12 counterpart because their whole C2,L channel is absent**:

| Representation | L | Missing rows | Paper P | Paper D | Blank |
|---|---:|---:|---:|---:|---:|
| 10 | 3 | 10 | 1 | 4 | 5 |
| 35 | 3 | 6 | 1 | 4 | 1 |
| 35prime | 0 | 1 | 0 | 0 | 1 |
| 35prime | 2 | 2 | 1 | 1 | 0 |
| 35prime | 3 | 1 | 0 | 1 | 0 |
| 81 | 3 | 1 | 0 | 0 | 1 |

This is all four 35prime rows plus 17 rows from the missing `(0,1),L3` block. The missing paper primaries are `(10,L3,+,4.215)`, `(35,L3,-,4.622)` and `(35prime,L2,+,4.692)`.

Of the 108 counterparts, **45 have raw KK source calculations and 63 have spectrum only**. Of the 45, 17 pass the explicit finite-window low-K energy diagnostic, four have a dominant projected candidate that fails an energy-mixing/window gate, and 24 have raw KK but no dominant retained projected candidate. The 17 include the vacuum/current/stress anchors. All 16 saved L3 counterparts have spectrum only; none has an N12 KK source calculation.

N12 comparisons use the N10 pooled C2,L energy rank and keep the raw N12 energy. They do not use nearest-energy matching, do not infer parity, and do not substitute projected mode numbers for raw ranks. SO(5) representation ambiguity at C2=20 and possible rank rearrangements remain explicit. These are conditional spectrum-coverage counts, not proof of 108 identical eigenstates across N.

## Paper entries with blank P/D

All 29 nonvacuum blank entries have historical N10 spectra: 11 have primary-subspace support, six are descendant-dominated, ten threshold-sensitive/mixed and two mixed in the historical finite-window KK diagnostics. Those labels are evidence to investigate, not completed conformal-family assignments.

At N12, **21 have conditional spectral counterparts and eight are missing**. Of the 21, **20 have no KK source calculation**. Only the paper row `(rep=10,L=1,P=+,Delta=4.515)` has an N12 KK calculation and a retained low-K energy candidate: N12 C2=3,L1 pooled rank 6, current-block raw index 10, raw Delta=4.5048317873, projected sigma_E=0.0172828624, dominant weight=0.9993579001. N12 parity remains unresolved, so even this result is a candidate correspondence, not a newly determined primary identity.

No new primary/descendant conformal-multiplet identity is certified by this audit. Determining descendants additionally requires the relevant parent/family and conformal-generator connections; absence from a retained low-K subspace alone does not provide that assignment.

## Files

- `table_vi_paper_inventory.csv`: exact printed inventory with original P/D blanks and source column/row anchors.
- `table_vi_coverage.csv`: all 129 rows, historical matching, conditional N12 matching and KK diagnostic fields.
- `channel_summary.csv`: representation/L counts, P/D/blanks, spectrum and KK availability.
- `N12_missing_rows.csv`: all 21 missing paper entries.
- `paper_PD_blank_rows.csv`: all 30 blank rows, including the separately identifiable vacuum.
- `paper_PD_vs_N10_KK_counts.csv`: paper identity labels against historical finite-window diagnostics.
- `summary.json`, `source_manifest.csv`: totals, caveats and input SHA-256 values.
- `tableVI_page16.png`: rendered source page used for visual verification.
