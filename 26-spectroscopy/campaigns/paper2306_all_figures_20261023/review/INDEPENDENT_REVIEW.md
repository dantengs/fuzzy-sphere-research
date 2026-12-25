# Independent scientific review, 2026-10-23

Scope: bounded review of the pinned arXiv:2306.16435v3 inventory, source/theory reconstruction, audited historical scans, spectrum/OPE counterparts, and the subsequently delivered N6 scan figures/tables. The final integrated coverage manifest was not yet present at this checkpoint. This review writes only to `review/`; it does not change production data or rerun eigensolvers.

**Checkpoint verdict: no numerical or provenance failure found in the reviewed deliverables. Acceptance is limited to the identities and coverage stated below. This is not a claim that all nine empirical figures or six empirical tables have been reproduced.**

## Reproducible independent checks

Run `python review/independent_checks.py`. The machine-readable results are in `independent_checks.json`.

| Check | Independently verified result |
|---|---|
| Frozen inputs | All 12 original source receipts and all 4 frozen snapshot hashes match the files read. |
| Figure 4 | All 124 exported points recomputed from original eigenenergies as `(E−E0)*alpha`; maximum discrepancy `8.88e−16`. N, L, P, raw identifiers and descendant offsets agree. |
| Figure 9c | All 28 points traced back to the original raw contraction CSV line references, including independent copies. Largest copy difference `6.47e−13`. All conversion factors `1`, `1/sqrt(2)`, `1/sqrt(5)`, `1/sqrt(40)` agree. |
| Historical scan normalization | 32 records, 192 dimensions; all exactly satisfy `2*(EX−E0)/(EJ−E0)`. All records carry `nf=4`, `Ne=2N`. |
| Table II | 31 rows = 30 supported P rows + 1 unresolved candidate. The 30 include vacuum, J and stress controls. |
| Table VI | Exactly all 129 available raw N10 rows with L≤3 and Δ<5.5 appear once. Of these, 80 have the additional stable P/D certificate. Frozen classifications: 40 P, 73 D, 16 mixed. |
| Latest extrapolation | Snapshot hash matches the latest systematic analysis: three D spectra and one independent OPE structure pass its conditional precision criterion. The two directed OPE records are not double-counted. |
| Figure 2 | 5,010 analytical CSV points independently replayed, using an exponential form for the real-fixed-point solution; maximum q discrepancy `4.44e−16`. Every ΔS relation agrees. |
| Table IV | All eight irrep dimensions agree both with Weyl's formula and with orbit-weighted Cartan multiplicities; all C2 and zero-weight totals agree. The convention-sensitive vector and adjoint sectors were derived directly from Eq. (A2)'s 4×4 matrices. |
| N6 extended scan | All 284 source rows checked; all 3,976 dimensions and energy differences recompute exactly. All 12 binary matrix files agree with their SHA receipts. This verifies algebra and frozen input identity, not off-reference PH or multiplet identity. |
| Figure 6b | Precisely two source rows at g=.9437: N6 ΔS=2.956272170912271 and N10 ΔS=2.831338018927556. No size-dependent tuned-g row enters this comparison. |
| Tables I/V | Exactly 7/42 and 35/210 original-grid cells filled, all from N6 and equal to source rows; missing J L2 rows stay empty. |

The Figure 4 and Figure 9c PNGs were visually inspected: labels, legends, data markers and notes are legible with no evident cropping. Their extra diagnostic subpanels must not be counted as additional coverage of original paper panels.

## Bounded findings and acceptance conditions

- **P1 acceptance condition — do not turn “all available levels” into “complete spectrum”.** The `spectrum_ope/coverage.json` and Table VI generation correctly retain partial certification. Matching 129 rows to the frozen CSV is a completeness check against that CSV, not against the Hilbert space or all symmetry sectors. The 137-operator count in the paper is also entangled with its Appendix B N8 versus Table VI N10 inconsistency. A final claim of full reproduction would therefore be unsupported. Preserve the distinction explicitly in the combined coverage table and final message.
- **P1 acceptance condition — candidate-only N/g scans.** `data_audit/DATA_AVAILABILITY.md` correctly rejects six-flavor `U1,h1` O(5) results and retains four-flavor `V/U` candidates. Its 32 records are not 32 independent couplings: duplicate solver/revision records occur at N10/N12. Lowest-C2 selection does not itself establish PH parity, primary identity, descendants, or a global ground state. Any upcoming broad-scan figure must preserve these limitations.
- **P1 acceptance condition — fixed-g size scaling requires a common g.** The Figure 4/9c sequence has `g_N=(0.86429028995,0.86143544646,0.87158297194,0.89037056629,0.914951,0.9437,0.97534771378)` for N5–11. These tuned values are appropriate to those panels, but cannot fill the paper's fixed-g Figure 6b/Table I columns. The current audit states this correctly.
- **P1 acceptance condition — no surrogate correlators or unqualified limits.** Figure 3 and Figure 9a,b require actual order-parameter and full equal-time correlator data. A truncated OPE sum would not supply those quantities without a separate completeness/error proof. The current bundle does not make that substitution. Table III's one admitted limit is route-conditional; `±0.057` is a model/window envelope, not a Gaussian error or a complete envelope over alternative operator-insertion routes.
- **P2 presentation — state the controls in primary counts.** “30 supported P rows, including vacuum/J/stress” is accurate; “30 new physical primaries” is not. The unresolved row remains U and must not be counted as P.
- **P2 presentation — final standalone captions should retain the tuning convention.** The Figure 4/9c source files have per-N tuning data in `spectrum_ope/data/normalization_constants.csv`, and coverage metadata states stress=3/current=2. The combined report should place this convention near the figures so a standalone reader does not mistake the x-axis sequence for fixed-g scaling.

These are acceptance conditions and wording limits, rather than defects already observed in the reviewed branch's numerical results.

## Table IV and Table V source issues

The Table IV X-column discrepancy is supported by an elementary independent calculation. With `J=[[0,I],[-I,0]]` from page 3 and `X2=(12)(34)` from Eq. (A2), the primitive two-form

`v=e1∧e3−e2∧e4`

is the vector irrep's unique zero-Cartan-weight state. Direct action gives `X1 v=+v` and `X2 v=−v`. The rendered original page 15 places that vector state under `(−,+)`. On the adjoint Cartan subspace, X1 reverses both generators while X2 exchanges them, giving `(−,+)` and `(−,−)`; the original page prints `(+,-)` and `(−,−)`. The implementation's complete eight-row comparison agrees after a global exchange of X1 and X2. This supports the bounded statement **“the published multiplicities agree after X1↔X2 exchange relative to Eq. (A2)”**. It does not establish which convention the authors intended to change. The delivered table transparently uses Eq. (A2).

Table V's page-15 b/c labels are also visibly inconsistent with their derivative formulas: b is the spin-1 first derivative of scalar φ, while c is the spin-2 symmetric traceless second derivative. The reconstruction should use those actual angular momenta and disclose the source label interchange. This does not license assigning descendant identity from L and C2 alone.

## Coverage that still needs final integration review

At this checkpoint: Figures 1/2 and Table IV are conceptual/analytical outputs; Figure 4 is a supported-family counterpart; Figure 9c contains all four finite-N channels; Tables II/III/VI are bounded counterparts with the qualifications above. Figure 3, Figure 8 and Figure 9a,b remain missing from admissible existing numerical data. Figures 5–7 and Tables I/V are now reviewed and must be rated partial/candidates even where all layout panels can be populated at a single N. Final integrated file existence and panel accounting need a follow-up pass.

Using the source's 29 main lettered panels, the accounting is: 6 conceptual/analytical panels (Fig1 a/b, Fig2 a–d), 3 supported-family counterparts (Fig4), 11 partially populated/candidate or finite-N-only counterparts (Fig5 a–d, Fig6 a/b, Fig7 a–d, Fig9c), and 9 missing empirical panels (Fig3 a–c, Fig8 a–d, Fig9a/b). Splitting Fig1b's three scenarios adds two conceptual subpanels and gives 31; the added Fig4 diagnostics and four subplots used to display Fig9c must not inflate original-panel coverage.

## Scan visual follow-up and repair request

Figure 5, Figure 6, Figure 7 and Table V renders were inspected. No cropping or substantial label overlap was visible. The source code uses the correct Table V b/c angular momenta, L1/L2 respectively; no derivative-order reversal remains.

**P2 actionable finding sent to the integrator:** the initial standalone Figure 7 render showed definite `(L,P,rep)` and monopole labels without an on-image candidate/PH qualifier, although its source CSV correctly marked PH and off-reference primary identity unverified. Figure 5 also needed the same qualifier. Add a clear figure-wide note or use candidate/C2-only titles before export. The phrase “rank-2” in Figure 5b refers to energy ordering, but can be misread as tensor rank; replace with “energy rank 2” or “second C2=3, L=1 level”. Numerical data do not need modification. Repair confirmation should be recorded when the regenerated figures are available.

**P2 closed after follow-up:** inspected the regenerated Figure 5 and Figure 7 PNGs and their current `make_scan_figures.py`. Both now carry visible on-image “Off-reference curves: low-C2[/rank] candidates; parity and primary identity unverified.” notes. Figure 5b now reads “curl J candidate (ell=1)”, removing the rank ambiguity. Notes and labels fit within the canvas; this finding is resolved.

**New Figure 9c common-axis layout accepted:** inspected `spectrum_ope/outputs/Fig09c_common_axis.png` and `make_fig09c_common_axis.py`. It reuses the already-audited 28-point CSV without fitting or new normalization. The four channel magnitudes share the same y axis, x is 1/N, color/marker encodes channel, and the legend distinguishes internal T from stress. The lines stop at the measured N5–11 range even though x=0 is displayed; no extrapolated intercept is plotted. The legend and caption are legible and do not cover data. This is one original Figure 9c panel; the prior four-channel detail sheet remains supplementary and adds no original-panel coverage.

The separate possible Figure 3b normalization recovery was not accepted or counted by this review: its operator/source-lock provenance remains a separate pending audit. Until that audit passes, the nine missing empirical panels above remain the correct default.

## 主线程后续追加（不冒称前述独立审查覆盖）

新增既有调优58点已逐条对原始selected_g收据核对（N11保留叙述/签署来源），用Delta_stress=3+F补入TableV的N7/N8/N9、g=.9三格。当前TableV为38/210，原独立审查的35/210是追加前版本；其余量不变。新增没有本征计算。
