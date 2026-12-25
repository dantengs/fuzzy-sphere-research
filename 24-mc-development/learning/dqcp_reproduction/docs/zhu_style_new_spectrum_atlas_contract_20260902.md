# Figure contract: Zhu-style new K-supported spectrum atlas

Contract ID: `dqcp-zhu-style-new-spectrum-atlas/v1.0.0`  
Date: 2026-09-02  
Project state: `dqcp-new-spectrum-atlas-v1`

## Core conclusion

The 49 new finite-size, K-supported levels occupy structured SO(5)-representation/spin sectors, with several parity-even rows close in scaling dimension to Lambda=19 extremal-functional roots, while root coverage and retained multiplicity are strongly sector-dependent.

The visual unit is a finite-size level or a raw eligible bootstrap root. The atlas is not a conformal-multiplet reconstruction, an operator assignment, a continuum extrapolation, or a descendant/trajectory diagram.

## Figure and export contract

- Archetype: `quantitative grid / large spectrum atlas`.
- Backend: Python/matplotlib exclusively for drawing, preview, export, and visual QA.
- Target size: 183 mm wide x 220 mm high (double-column; below the 230 mm height limit).
- Axes: shared `spin ell` x-axis and shared `scaling dimension Delta` y-axis across all representation panels.
- Typography: serif text and math typography to retain the visual grammar of the paper reference; framed axes and inward ticks.
- Primary editable outputs: SVG with `svg.fonttype = none`; PDF with `pdf.fonttype = 42`.
- Raster outputs: PNG and TIFF at 600 dpi.
- Source-data outputs: normalized fuzzy-point, T-prime-supplement, bootstrap-root-bar, panel-summary, and source-manifest CSV files.
- Machine audit: a manifest/QA JSON records data counts, allowed encodings, root-selection semantics, export settings, and file hashes.

## Evidence chain and panel map

The grid uses two columns and four rows. The representation panels are deliberately wide, following the reference figure's horizontal spin-versus-dimension grammar.

| Panel | Content | Unique evidence carried |
|---|---|---|
| a | SO(5) representation 5 | K-supported levels at spins 2 and 3 and all eligible Lambda=19 roots in those exact sectors. |
| b | SO(5) representation 10 | K-supported levels at spins 1 and 3 and the pronounced multi-root structure at spin 1. |
| c | SO(5) representation 14 | K-supported levels at spins 2 and 3, all matching root bars, plus the separately styled legacy-P projected T-prime supplement at spin 0 and its exact-sector root. |
| d | SO(5) representation 30 | Parity-odd K-supported levels and matching exact-sector roots, without treating root parity as known. |
| e | SO(5) representation 35 | The densest representation panel, showing the spin-1, spin-2, and spin-3 occupancy and retained root multiplicity. |
| f | SO(5) representation 35-prime | Parity-separated spin-0/spin-2 finite-size levels and their exact-sector roots. |
| g | SO(5) representation 81 | K-supported spin-2/spin-3 levels and the explicit absence of eligible Lambda=19 roots in these sectors. |
| h | Legend and interpretation contract | N marker grammar, fuzzy parity fill, bootstrap-parity-unavailable bars, T-prime supplement styling, and non-claim statement. |

Hero evidence is the complete seven-panel representation landscape. Validation evidence is the overlaid, non-deduplicated exact-sector root-bar layer. The legend/contract panel is a semantic control that prevents false operator, parity, or trajectory readings.

## Source mapping

| Figure layer | Authoritative input | Selection and normalization |
|---|---|---|
| 49 K-supported finite-size markers | `dqcp_analysis/results/bootstrap_new_spectrum_compare/fuzzy_level_49.csv` | Preserve every row and stable `fuzzy_level_id`; map `so5_rep_canonical`, integer `spin`, exact `delta`, `norb`, `fuzzy_parity`, and historical `paper_classification`. |
| Eligible Lambda=19 root bars | `bootstrap_root_raw_57.csv` | Keep every row with `comparison_eligible=True` whose exact `(canonical_representation, spin)` occurs in the 49-row atlas or the T-prime supplement. Preserve raw-root identity; do not deduplicate equal or close dimensions. |
| Candidate-edge audit | `candidate_edges_full.csv` | Used only to audit exact rep/spin compatibility and multiplicity. It does not choose the bars and does not create connectors. |
| Fuzzy dispositions | `dispositions.csv` | Confirms that parity-minus rows remain visible even though they produce no scalar-vst comparison edges. |
| Root dispositions | `bootstrap_root_dispositions.csv` | Confirms that boundary/objective roots remain in the raw base but are not drawn as eligible bars. |
| T-prime supplement | `tprime_supplemental_comparison.csv` | Plot four N=5--8 projected legacy-P points at representation 14, spin 0, with a separate outline treatment and explicit supplement label. |

Historical `D/U` provenance is retained in the normalized point CSV and caption but is not encoded in the panel glyphs. This reserves marker shape/color for `N_orb` and fill for exact fuzzy parity.

## Encoding contract

- `N_orb=5`: blue circle (T-prime supplement only).
- `N_orb=6`: teal upward triangle.
- `N_orb=7`: green square.
- `N_orb=8`: yellow downward triangle.
- `N_orb=9`: orange diamond is part of the historical reference grammar but is not instantiated in data or legend.
- `N_orb=10`: red star is part of the historical reference grammar but is not instantiated in data or legend.
- Filled marker: fuzzy parity `P=+`.
- Open marker: fuzzy parity `P=-`.
- Short horizontal grey/black bar: one eligible Lambda=19 raw root at the exact panel representation and spin; bootstrap spacetime parity unavailable.
- Offset position is a display-only dodge around the integer spin. It separates N values and repeated finite-size levels; the integer spin remains the scientific x-coordinate in source data. Within-N dodging is applied only to final-size collision groups and must leave every main-marker centre at least 6 pt from every other centre in the same panel. In the current data, only rep-35, spin-2 `n6_level_0095` is additionally dodged, from the N6 base position 2.120 to 2.230; `n6_level_0089` remains at 2.120.
- No cross-N line, no point-to-root connector, and no descendant/integer-spacing reference bar is permitted.
- T-prime supplement: the same N color/shape grammar with an additional violet halo, labeled as a projected legacy-P supplement outside the 49-row D/U scope.

## Missing-root and multi-root semantics

- No bar at a fuzzy sector means no eligible Lambda=19 root is available in that exact representation/spin sector; it does not mean the finite-size level is false.
- Several bars at one integer spin retain the exported root multiplicity. Bar position does not assign a finite-size marker to a root. The vertically near-degenerate rep-14, spin-2 roots `r32|T|l2|i1` and `i2` use non-overlapping display slots centred at ell−0.18 and ell+0.18 with half-width 0.15; their exact spin, Delta, and raw IDs are unchanged.
- Bar parity is always `unavailable`; fuzzy marker fill must never be transferred to a bootstrap root.
- Weak-OPE eligible roots are retained. No OPE-weight threshold is used to suppress a bar.

## Reviewer risks and hard safeguards

1. **False conformal trajectory or multiplet.** Draw no connections across N, spin, roots, or panels; use representation titles rather than multiplet/operator names.
2. **False descendant or integer-spacing claim.** Draw no paper-style anticipated-level bars; only raw eligible Lambda=19 root bars are permitted.
3. **Bootstrap parity inference.** Encode bootstrap roots by neutral horizontal bars and explicitly label their parity unavailable.
4. **Root deduplication.** Preserve every eligible raw-root ID in normalized source data and render multiple bars in the same sector with deterministic small horizontal staggering.
5. **Overplotting.** Use deterministic N offsets plus within-N duplicate offsets; never jitter Delta.
6. **Marker fabrication.** Instantiate and legend only observed N=5--8. N=9/N=10 shapes/colors may be documented as the inherited grammar but cannot appear in output artists or normalized plotted rows.
7. **Weak-OPE omission.** Select bars by `comparison_eligible` and exact sector only, never by OPE magnitude or diagnostic-nearest status.
8. **Old/new contamination.** The 49-point K-supported D/U layer and four-point T-prime supplement are separate normalized tables and separate artist groups.
9. **Historical D/U erasure.** Retain `paper_classification` and `candidate_origin` in normalized source data and state the 49-row D/U scope in the caption.
10. **Representation-81 ambiguity.** State the exact spin-2/spin-3 root-coverage gap directly in panel g and in the caption.

## Exact differences from the paper reference

The atlas borrows information architecture and visual grammar only: Delta versus spin ell, serif math typography, framed axes with inward ticks, lowercase panel letters, N-specific color/shape encodings, fuzzy parity fill/open markers, and horizontal reference objects.

It differs scientifically and graphically in all of the following ways:

1. The paper organizes three claimed conformal multiplets; this atlas organizes seven canonical SO(5) representations and makes no multiplet claim.
2. The paper shows N=5--10 multiplet data; the 49-row atlas contains only N=6--8, with N=5 appearing solely in the separately identified T-prime supplement.
3. The paper's horizontal bars are anticipated integer-spaced conformal levels; this atlas's bars are individual eligible Lambda=19 raw roots at exact representation and spin.
4. The paper uses filled/open markers for known descendant parity in its current panel; this atlas uses fill/open for the exact fuzzy parity of every finite-size row and assigns no parity to root bars.
5. The paper's panels support descendant organization; this atlas forbids cross-N lines, descendant bars, point-root connectors, and operator labels.
6. The atlas retains all multi-root sectors, explicitly marks missing-root sectors, includes weak-OPE roots, and exposes raw identifiers in source data.
7. The T-prime series is a projected legacy-P supplement outside the 49 new K-supported historical D/U candidates and is visually and textually separated.

## Acceptance gates

- Exactly 49 K-supported fuzzy markers plus four T-prime supplement markers.
- Main-layer parity count exactly 24 filled and 25 open.
- N counts: main layer N6/N7/N8 only; supplement N5/N6/N7/N8 exactly once each.
- All and only eligible exact-sector root rows rendered, with raw-root identity preserved and no dimension deduplication.
- No N9/N10 artist or legend entry.
- Every pair of main-marker centres is separated by at least 6 pt at the declared final size; within-N dodge is used only for collision groups.
- The rep-14, spin-2 `i1/i2` root-bar slots do not overlap horizontally and retain their exact raw IDs and Delta values.
- No path connecting fuzzy points and no descendant/integer-spacing bar.
- SVG keeps text editable; SVG/PDF/PNG/TIFF exports exist at the declared final size, with PNG/TIFF at 600 dpi.
- Full-size and print-size PNG inspection passes for readability, clipping, overlap, and semantic clarity.
