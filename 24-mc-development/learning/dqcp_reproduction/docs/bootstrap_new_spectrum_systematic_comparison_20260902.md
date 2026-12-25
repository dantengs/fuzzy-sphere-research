# Systematic comparison of new K-supported finite-size levels with Lambda=19 roots

**Result.** The new K evidence creates several close *candidate* comparisons to the
current DQCP `vst` Lambda=19 extremal-functional spectrum, most visibly the N=8
`(10,l=1)+` and `(35,l=1)+` rows.  The result is sector-dependent: it does not
establish CFT operator identities, collapse multi-root sectors, or resolve the
representation-81 spin-2/spin-3 coverage gap.

This report implements
`dqcp-bootstrap-new-spectrum-compare/v1.0.0` and is deliberately a
provenance-preserving finite-N comparison.  Its definitions, source hierarchy,
and hard validation gates are in
[bootstrap_new_spectrum_comparison_contract_20260902.md](bootstrap_new_spectrum_comparison_contract_20260902.md).

## Reproducibility and products

From the repository root, regenerate all derived tables and the figure with:

```powershell
& C:/Users/researcher\AppData\Local\Programs\Python\Python314\python.exe dqcp_reproduction\dqcp_analysis\compare_new_k_spectrum_bootstrap.py
& C:/Users/researcher\AppData\Local\Programs\Python\Python314\python.exe -m unittest dqcp_reproduction\dqcp_analysis\test_compare_new_k_spectrum_bootstrap.py
```

The script uses only the Python standard library plus matplotlib for the
figure; it does not use pandas and it does not modify any sibling `SO5DQCP`
file.  Inputs are recorded with absolute paths, hashes, and row counts in
`source_manifest.csv` (`source_manifest.csv`).
`upstream_run_id` for the raw Lambda=19 export remains
`unresolved_local_export`, because the originating notebook/checkpoint is not
present locally.

The output directory is
`bootstrap_new_spectrum_compare` (`bootstrap_new_spectrum_compare`):

- `all_level_summary.csv` — all 49 finite-N levels, including the 25 retained
  parity-minus dispositions and at most one diagnostic root per available row.
- `candidate_edges_full.csv` — the non-lossy many-to-many comparison table:
  every eligible Lambda=19 root in each exact `(SO(5) representation, spin)`
  sector is retained.
- `fuzzy_level_49.csv`, `bootstrap_root_raw_57.csv`, `dispositions.csv`, and
  `bootstrap_root_dispositions.csv` — normalized source-level evidence, all 57
  raw roots, all fuzzy exclusions, and the 14 explicitly ineligible raw roots.
- `n8_compact_comparison.csv` and the two `trajectory_*.csv` files — compact
  audit view and clearly provisional ordinal groupings.
- `tprime_supplemental_comparison.csv` — the separately reported projected
  `T'` sequence; it is kept outside the 49-row newly K-supported D/U scope.
- `summary.json` and `validation_report.json` — machine-readable findings and
  validation evidence.
- `new_k_lambda19_comparison.svg`, `.pdf`, `.png`, and 600-dpi `.tiff` — the
  editable/vector and publication-preview forms of the figure.

## Comparison contract and safeguards

An edge is generated only by exact canonical representation and integer spin;
Delta is not used to join a fuzzy level to a root.  The canonical mapping keeps
`35` and `35prime` distinct.  The fuzzy-side parity scope is hard-coded as
`P=+` in scope and `P=-` retained but out of scope.  Lambda=19 root spacetime
parity is not exported and is stored as `unavailable` rather than inferred from
the crossing-channel suffix.

For every edge, the signed residual reported here is

```text
r_delta_pct = 100 * (Delta19 / Delta_fuzzy - 1).
```

The inherited `|r_delta_pct| <= 5%` band is a display convention from the
earlier exploratory U+ table.  It is neither a common uncertainty interval nor
an assignment criterion.  If a sector has several eligible roots, all remain
in `candidate_edges_full.csv`.  A deterministic smallest-absolute-residual root
is tagged `diagnostic_nearest` solely for compact tables and connectors; it is
not an inferred operator identity.  Ties within `1e-12` are kept and are
rendered deterministically by raw-root key.

All Lambda=19 roots have `rank_one_status=diagnostic_unavailable`.  The
implementation also attaches Lambda15-to-Lambda19 evolution only through the
producer's `ordered_after_boundary_filter` table and reports unmatched roots as
such; it never reconstructs that pairing by cross-cutoff nearest Delta.
Lambda=23 O(5) vector/Wilson--Fisher data are prohibited inputs and are absent
from the manifest.

## Quantitative audit

The full scope has 49 unique K-supported finite-size levels: 24 parity-plus
rows in scope (7 historical `D`, 17 historical `U`) and 25 parity-minus rows
retained out of scope.  The raw Lambda=19 source has 57 unique raw keys; its
43-row filtered/root export links uniquely back to that raw snapshot.  There
are 49 candidate edges for 19 available in-scope fuzzy rows.  Seventeen of
those rows are in multi-root sectors and only two in unique-root sectors; five
in-scope rows have no Lambda=19 root.  Thirteen of the 19 diagnostic residuals
fall inside the inherited 5% display band.

The N=8 compact audit is the most direct check of the requested residual
convention:

| Sector | Fuzzy Delta | Diagnostic Lambda=19 Delta | r_delta_pct | Status |
|---|---:|---:|---:|---|
| `(10,1)+` | 4.53892732490511 | 4.48103437923023 | -1.275476% | multi-root diagnostic |
| `(35,1)+` | 4.86144206841912 | 4.83878926930798 | -0.465969% | multi-root diagnostic |
| `(35prime,0)+` | 4.92063911886930 | 4.68494480492984 | -4.789913% | unique-root sector candidate |
| `(35,3)+` | 5.30280394800297 | 5.10884959043838 | -3.657581% | multi-root diagnostic |
| `(5,3)+` | 5.48720045582022 | 4.67957559970269 | -14.718341% | multi-root diagnostic; outside display band |
| `(81,2)+`, `(81,3)+` | 4.77500179327219; 5.13107044886522 | — | — | Lambda=19 sector unavailable |

Thus `(10,1)+` and `(35,1)+` are close numerical candidates, while `(5,3)+`
demonstrates a clear tension under the descriptive 5% convention.  Neither
statement changes the rows' historical `D`/`U` labels, turns a K-supported row
into a confirmed primary, or assigns a branch within a multi-root sector.

## Separate projected T' supplement

The new-spectrum report also contains a projected tensor-scalar `T'` sequence
in `(14,0)+`.  This is a legacy-`P` family with new projection/OPE evidence, not
one of the 49 newly K-supported historical `D/U` rows, so it is compared in a
separate table rather than silently enlarging the contract scope.

| N | projected fuzzy Delta(T') | Lambda=19 Delta | r_delta_pct | fuzzy f(phi phi T') |
|---:|---:|---:|---:|---:|
| 5 | 4.508122198 | 4.977740102 | +10.417151% | 0.031423837 |
| 6 | 4.449729870 | 4.977740102 | +11.866119% | 0.039975099 |
| 7 | 4.409099877 | 4.977740102 | +12.896969% | 0.046658347 |
| 8 | 4.381461452 | 4.977740102 | +13.609127% | 0.052041259 |

The simple linear-in-`1/N` diagnostic gives `Delta(T',infinity) = 4.168056`,
for which the same Lambda=19 root is 19.425932% higher.  This trend is therefore
not a close dimension match.  The fuzzy coefficient in the last column is not
compared numerically with `lambda_eff=0.485861`: the former is one projected
three-point coefficient, whereas the latter is the Euclidean norm of a mixed-
correlator OPE vector.  A component map and common normalization are required
before an OPE-coefficient comparison is meaningful.

## Figure contract and caption

Quantitative comparison grid (`new_k_lambda19_comparison.png`)

**Figure.** Quantitative, provenance-preserving comparison of new K-supported
fuzzy-sphere levels with Lambda=19 DQCP `vst` roots. **a**, selected N=6–8
sequences linked only by the atlas within-sector ordinal hint; coloured points
are historical `D` (blue) or `U` (red) K-supported finite-N candidates, while
black ticks are diagnostic-nearest roots.  These lines are provisional tracks,
not state fingerprints or continuum fits. **b**, signed N=8 diagnostic
residuals for every available in-scope row; green is the inherited 5% display
band and does not imply an identification. **c**, coverage/status counts:
25 retained parity-minus out-of-scope rows, five unavailable root sectors, two
unique-root diagnostics, and 17 multi-root diagnostics.  Bootstrap parity and
rank-one status are unavailable; weak-OPE roots and every co-sector root remain
in the source tables.  No common finite-size/bootstrap uncertainty model is
claimed.

## Remaining nonclaims and open items

Cross-N IDs are atlas ordinal hints and remain provisional.  No common
finite-size/EFM uncertainty model permits a scientific outlier significance or
continuum extrapolation.  The root export has no per-root spacetime parity, no
same-run rank-one diagnostic, and no representation-81 roots at spin 2 or 3.
Multi-root sectors require explicit future branch/family provenance before any
assignment tier can be promoted beyond `multi_root_unassigned`.
