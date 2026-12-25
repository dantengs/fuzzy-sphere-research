# Caption and notes: Zhu-style new K-supported spectrum atlas

## Manuscript-ready caption

**Figure X | Representation-resolved atlas of new K-supported finite-size levels and Lambda=19 roots.** **a–g**, Scaling dimension, Delta, versus integer spin, ell, for the canonical SO(5) representations 5, 10, 14, 30, 35, 35-prime, and 81, respectively. The 49 main markers are the complete newly K-supported historical D/U finite-size scope at N-orb=6–8; each marker is one retained level rather than an inferred infinite-volume operator. Marker color and shape follow the system-size grammar of the paper reference: blue circles, teal upward triangles, green squares, and yellow downward triangles denote N-orb=5, 6, 7, and 8, respectively. N-orb=5 occurs only in the separate T-prime supplement. Filled markers indicate exact fuzzy parity P=+, and open markers indicate exact fuzzy parity P=−. System-size offsets and the single additional within-N collision dodge are display-only: `n6_level_0089` remains at x=2.120 and `n6_level_0095` is shown at x=2.230, while both retain integer spin 2 and their exact Delta values. Short grey horizontal bars show every eligible Lambda=19 extremal-functional root in the same canonical representation and integer-spin sector as at least one displayed fuzzy or T-prime row (27 bars total). Multiple roots in a sector are retained without deduplication; bar staggering is display-only. The near-degenerate rep-14, spin-2 roots `r32|T|l2|i1` and `i2` occupy separate left/right slots centred at ell−0.18 and ell+0.18 with half-width 0.15, while retaining their exact spin, Delta, and raw identities. Bootstrap spacetime parity is unavailable and is not inferred from the fuzzy marker fill or the crossing-channel spin-selection suffix. The violet-halo markers in **c** are four N-orb=5–8 projected legacy-P T-prime supplement levels in representation 14, spin 0; they are not part of the 49 newly K-supported D/U rows. No bar in a displayed sector means that the current Lambda=19 export has no eligible root in that exact sector, most visibly for representation 14 at spin 3 and representation 81 at spins 2 and 3. **h**, Encoding and scope contract. No markers are connected across N or spin, and the bars are neither conformal predictions nor descendant/integer-spacing levels. The atlas therefore makes no conformal-multiplet, trajectory, continuum-extrapolation, branch-assignment, or operator-identity claim.

## Source-data and rendering notes

- Main markers: `fuzzy_level_49.csv`, normalized to `zhu_style_new_spectrum_atlas_fuzzy_points.csv` with stable finite-size IDs, historical D/U provenance, exact representation/spin/parity, and the rendered N grammar.
- Root bars: `bootstrap_root_raw_57.csv`, normalized to `zhu_style_new_spectrum_atlas_bootstrap_root_bars.csv` by the rule `comparison_eligible=True` plus exact representation/spin membership in the displayed main or T-prime sector universe. OPE magnitude and diagnostic-nearest status are not selection filters.
- Exact-sector and exclusion audits: `candidate_edges_full.csv`, `dispositions.csv`, and `bootstrap_root_dispositions.csv`. These inputs audit provenance and exclusions but do not create point-root connectors.
- T-prime supplement: `tprime_supplemental_comparison.csv`, normalized separately so the four projected legacy-P rows cannot be confused with the 49 K-supported historical D/U candidates.
- Root bars by representation: 5: 4; 10: 7; 14: 5; 30: 3; 35: 6; 35-prime: 2; 81: 0.
- Main marker counts: N-orb=6: 19; N-orb=7: 15; N-orb=8: 15. Fuzzy parity counts: 24 filled P=+ and 25 open P=−. The supplement contributes one marker at each N-orb=5, 6, 7, and 8.
- Historical D/U provenance is retained in source data and stated in the caption but is not given a competing glyph channel. This keeps size encoded only by color/shape and fuzzy parity encoded only by fill.

## Interpretation limits

K support is finite-N primary-subspace evidence; it does not by itself establish an infinite-volume CFT primary. The Lambda=19 bars are raw eligible extremal-functional roots, not conformal predictions, descendant levels, or assignments to nearby fuzzy markers. Root spacetime parity and same-run rank-one diagnostics are unavailable. Several sectors contain multiple roots, and no root branch is selected by proximity. Weak-OPE eligible roots are retained. No common finite-size/bootstrap uncertainty model, continuum extrapolation, or state-fingerprint trajectory is used.

The T-prime fuzzy projected coefficient and the bootstrap mixed-correlator vector norm remain normalization-incommensurate and are not compared as OPE coefficients. Representation 81 has no eligible Lambda=19 roots at the displayed spins 2 and 3 in the current export; this is a coverage gap, not evidence against those finite-size levels.

## Visual QA record

- Final dimensions: 183 mm x 220 mm.
- Vector/editability: SVG text remains text (`svg.fonttype=none`); PDF uses TrueType text (`pdf.fonttype=42`).
- Raster exports: PNG and TIFF at 600 dpi; a 150-dpi same-size print-preview is supplied for layout inspection.
- Full-resolution and print-size review: no clipping, panel-title collision, legend collision, or T-prime/data-label collision was observed. Every main-marker centre is separated by at least 6 pt at final size. Filled/open parity remains distinguishable; the rep-14 near-degenerate root bars occupy distinct horizontal slots; all multi-root bars remain visible; rep-14 and rep-81 missing-root annotations remain readable.
- Deterministic artist audit: 49 fuzzy `PathCollection` artists, four T-prime data-marker `PathCollection` artists, four decorative T-prime halos, 27 bootstrap-root `LineCollection` artists, and zero fuzzy/T-prime `Line2D` connecting paths.
