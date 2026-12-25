# Independent baseline review: SO(5) DQCP spectrum and OPE claims

Date: 2026-09-01  
Project-state version: `so5-dqcp-20260901-continuation-v1`  
Role: independent SO(5)-results reviewer  
Scope: baseline artifacts only; the later `dqcp_k_projection` workstream is intentionally outside this review.

## Verdict

**CONDITIONAL** (confidence **0.93**).

The local low-size calculation does reproduce the printed Table-II dimensions at
`N_orb=6,7,8` and reproduces the paper's stated *linear* `1/N_orb` extrapolations
for `f_phi_phi_S`, `f_phi_phi_J`, and `f_phi_phi_T`.  The stress result is also
numerically coherent once the paper source is read as a whole: Appendix D, Fig. 9c,
the present implementation, and the Ward identity all select approximately
`0.171`, whereas Table III alone prints `0.121(8)`.  This is a localized source
normalization conflict and is not evidence that the computed `0.170916` is wrong.

The baseline is not a full pass because (i) the L1 primary/descendant labels are
ordinal transfers rather than independently identified conformal states, (ii) the
small-size thermodynamic intercepts have substantial fit-model systematic
uncertainty, and (iii) the incomplete remote `N_orb=10` calculation is represented
locally only by a checkpoint and hashes, not by the sector data needed for
independent verification.  A concrete representation-canonicalization defect found
in the first review was corrected and independently verified on 2026-09-02; the
FFK atlas and the separate master-table consumer are both repaired as documented
below.

## Evidence classification

| Claim | Review status | Decisive evidence and boundary |
|---|---|---|
| The model is the four-flavour, half-filled Sp(4) ~= SO(5) DQCP, not the six-flavour O(5) vector model. | **Proven in code.** | `dqcp_analysis/so5_dqcp_ope.jl:135-137` and `src/so5_dqcp_spectrum.jl:126-128` set `nf=4`, `ne=2*nm`.  The separate Fitzpatrick generator sets `nf=6` in `o5_run/o5_fitzpatrick_generator.jl:225`. |
| All twelve named Table-II values are present at `N=6,7,8` and agree with the printed three-decimal values. | **Proven as a rounded-value reproduction.** | The three comparison files have 12/12 rows; maxima are `4.75802e-4`, `4.90e-4`, and `4.97799e-4`.  `I=0` is trivial, `J=2` is the energy calibration, and stress is the tuning condition, so these three are not independent physics checks. |
| The local full-spectrum labels `(SO(5), ell, P)` are exact. | **Partly proven.** | Hamiltonian residuals are small and the tabulated `L^2`/`C_2` expectations lie near allowed eigenvalues.  The production spectrum code does not store `||(L^2-l(l+1))psi||`, `||(C_2-c_R)psi||`, operator variances, or commutator residuals; therefore “strict” is stronger than the stored audit supports for every retained state. |
| The twelve named trajectories are continuous with no channel swap. | **Plausible, not proven.** | Their energies are smooth and their exact-channel ordinals do not change.  The matching is nevertheless defined by energy ordinal; no cross-size overlap or other state fingerprint excludes a swap/mixing in a dense same-quantum-number channel. |
| The N<=8 P/D/U assignments are conformal classifications. | **Provisional by construction.** | `build_so5_ffk_atlas.py` transfers Table-VI labels by `(rep,ell,P,energy ordinal)` and then evaluates integer-gap residuals.  No DQCP-specific `K^dagger K` entered the baseline.  Large residuals in the retest queue correctly prevent treating these transfers as proof. |
| The four reported `phi x phi` values are paper-normalized OPE quantities. | **Proven as positive magnitudes in the paper's selected components, with one source conflict.** | `so5_dqcp_ope.jl:196-205` implements the Appendix-D prefactors and a vacuum-to-phi denominator, and forward/backward magnitudes agree to `<=8.9e-16`.  All four use `abs`, so phase/sign conventions are not established. |
| The 64 atlas edges are OPE coefficients. | **Rejected, and the baseline labels them correctly.** | They lack the CFT prefactor and primary projection and are stored as `normalized_raw_matrix_element_not_bootstrap_OPE`. |
| The linear `N=5..9` OPE intercepts are thermodynamic estimates. | **Only a reproduction of the paper's chosen ansatz.** | Linear intercepts reproduce the paper, but quadratic `1/N` fits shift appreciably; see the fit audit below.  Coupling sensitivity and larger-size control are absent locally. |
| Remote `N=10` spectrum/OPE is complete. | **False.** | The checkpoint reports spectrum sectors 1-12 of 20 and OPE `zero` plus weight-11 sectors 1-3 only.  There is no merged N=10 result. |
| `lambda_TTT`, `lambda_STT`, and `lambda_SSS` have been reproduced. | **False and correctly registered as unimplemented.** | `reference/so5_ope_target_registry.csv` requires new microscopic operators and SO(5) normalization. |

## Stress-tensor sqrt(2) localization

This discrepancy is **not an SO(5) Clebsch--Gordan ambiguity**.  The stress tensor
is an SO(5) singlet; the external zero-weight vector uses the normalized `e_2=1`
component.  The relevant nontrivial factor is the Lorentz spin-2 state/component
normalization:

- The paper source gives
  `alpha(stress_(l,m)=(2,0))=sqrt(8/27)` at source line 841.
- Its final spherical-mode formula gives
  `f_phi_phi_stress=sqrt(15/8) * <phi|n_20|stress>/<phi|n_00|0>` at line 879.
- The implementation uses exactly `sqrt(15/8)` at
  `dqcp_analysis/so5_dqcp_ope.jl:197-199`.
- Fig. 9c visibly extrapolates the red stress series to about `0.171`; the
  computed linear intercept is `0.1709161266`.
- Table III alone prints `0.121(8)` at paper-source line 468.

The printed Ward formula is

```text
C_T = (3 Delta_phi / (4 f_phi_phi_stress))^2.
```

With `Delta_phi=0.584`, the three cases are:

| input | `C_T` | `C_T/(5*1.5)` |
|---:|---:|---:|
| Table III literal `0.121` | `13.103203` | `1.747094` |
| `sqrt(2)*0.121 = 0.171119841` | `6.551602` | `0.873547` |
| computed intercept `0.170916127` | `6.567229` | `0.875630` |

The paper reports `C_T=6.561=0.8748*(5 C_T^free)` with `C_T^free=1.5`.
Thus the Ward identity independently rejects the literal Table-III number in the
same convention and selects the Appendix/Fig. 9c/computation normalization.

**Proven:** there is a factor-`sqrt(2)` inconsistency internal to the paper source,
and the current computation follows the paper's Appendix-D formula.  
**Inferred:** Table III is most likely a transcription/normalization typo.  An
undocumented alternative Lorentz-component convention differing by `1/sqrt(2)`
cannot be excluded from the available source, so the baseline should not describe
the resolution as a derived SO(5) component conversion.

## Spectrum and representation audit

### Local Table-II reproduction

For `N=6` and `N=8`, locked-run metadata records Julia 1.10.12, FuzzifiED 1.3.0,
FuzzifiED_jll 1.2.4+0, the manifest hash, resource gates, and logs.  The current
calibration is `Delta_J=2`, while the chosen couplings are stress tuned.  The
nontrivial printed-value agreement is therefore strongest for the remaining nine
named levels.  This validates Hamiltonian sign, physical `V/U` versus package
`v0=-V/U`, energy units, and the named lowest-state selection to the precision of
the paper table.

The `N=7` spectrum artifact predates the current representation mapping and lacks
the same per-run metadata.  Its twelve named Table-II rows still agree with the
paper, but it should be regenerated under the locked harness for uniform
provenance.

### Concrete N=7 atlas defect (fixed and independently verified)

The first-pass implementation declared `C2_TO_REP[10] = "81"` but returned any
nonempty `so5_rep` text unchanged.  The older `N=7` file contains six rows whose
text is `C2=10.0`; therefore the original atlas contained six fake representation
labels and marked all six outside the Table-VI map:

```text
N=7, Delta=4.290705, ell=1, P=+, C2=10.0  -> U
N=7, Delta=4.765109, ell=2, P=+, C2=10.0  -> U
N=7, Delta=5.091636, ell=3, P=+, C2=10.0  -> U
N=7, Delta=5.286027, ell=1, P=-, C2=10.0  -> U
N=7, Delta=5.666226, ell=2, P=-, C2=10.0  -> U
N=7, Delta=5.931397, ell=3, P=-, C2=10.0  -> U
```

The corrected `canonical_rep` now detects a `C2=` placeholder, parses its Casimir,
and applies `C2_TO_REP`; ordinary canonical labels still pass through.  All six
rows now carry representation `81`.  The exact transfer checks are:

```text
Delta=4.290705209686192, ell=1, P=+
  channel ordinal = 1
  track = rep=81|l=1|p=+|n=1
  Table-VI row = 121, class = P
  family = family:rep=81|l=1|p=+|n=1

Delta=5.286026842964777, ell=1, P=-
  channel ordinal = 1
  track = rep=81|l=1|p=-|n=1
  Table-VI row = 123, class = D
  parent = rep=81|l=1|p=+|n=1
  family = family:rep=81|l=1|p=+|n=1
  descendant level = 1
  gap = 0.9953216332785848
  conformal residual = -0.004678366721415195
```

The other four rows map as expected: the `ell=2,+` and `ell=3,+` rows transfer
the Table-VI `U` labels, while the `ell=2,-` and `ell=3,-` rows remain outside the
Table-VI map and are `U`.  The two transferred P/D rows receive `transferred_high`
confidence under the existing heuristic and low K-retest priority; the two mapped
`U` rows inside `Delta<5.5` remain in the K-retest queue at medium priority.

An independent clean rebuild into a temporary directory produced 641 spectrum
rows, 24 families, 29 OPE records, 64 raw matrix-element edges, and a 171-row K
retest queue.  SHA-256 hashes of all six generated files exactly matched the
workspace outputs.  The full Python suite now has 36 passing tests.

Downstream count changes from the pre-fix atlas are:

| N=7 field | before | after | delta |
|---|---:|---:|---:|
| primary | 21 | 22 | +1 |
| descendant | 50 | 51 | +1 |
| unclassified | 81 | 79 | -2 |
| transferred-high | 37 | 39 | +2 |
| K-priority medium | 66 | 64 | -2 |
| full K-retest queue (all N=6..8) | 173 | 171 | -2 |

Total spectrum rows (641), N=7 rows (153), family count (24), OPE count (29),
and raw-edge count (64) do not change.  The `81,ell=1,+` family now has
`delta_n7=4.290705209686192` and `max_abs_residual_n7=0.004678366721415195`.

No `C2=` placeholder remains anywhere in the six `so5_ffk_atlas` outputs, and all
spectrum/family/raw-edge representation fields belong to the declared canonical
set.  The legacy source CSVs necessarily still contain the placeholders.

The analogous combined-master-table defect was fixed and independently verified
in a second 2026-09-02 pass.  `build_master_table.py` now has the same explicit
Casimir map, parses a `C2=` representation placeholder, and passes the numeric `c2`
field from `computed_spectrum_records`.  The rebuilt
`results/master_operator_table.csv` contains exactly six N=7 computed-spectrum
rows with representation `81` and zero `C2=` placeholders in either representation
field.  Their spins, parities, and dimensions are unchanged; they correctly remain
`raw_level_unclassified/U` because the master table deliberately does not transfer
P/D labels to raw computed levels.

The master-table record count remains 972, with source counts unchanged:
129 published Table-VI rows, 43 bootstrap EFM roots, 10 separate unclassified
nearest-neighbor hypotheses, 512 computed spectrum rows, 78 computed dimensions,
156 computed OPE rows, and the remaining published/parameter records.  An
independent clean rebuild has SHA-256
`217A92C424DDE203BE41AF3CF7BFED1E32E5704879FB180D2098855B01AC7BEF`, exactly
matching the workspace result.

Declared bootstrap/fuzzy behavior did not regress.  All 13 declared fuzzy pairs
match exactly one published fuzzy row with the declared representation, spin,
dimension, and assignment method.  Ten have the corresponding bootstrap-root
annotation; the three deliberately excluded cases are the `s`, `v`, and `t`
external fields.  The 29 published Table-VI `U` rows have zero declared match
groups, including row 105, while all 10 nearest-neighbor hypotheses remain separate
`unclassified_nearest_hypothesis` records.  Independent field-by-field validation
found zero mismatches.

The FFK-atlas unit test directly checks `canonical_rep("C2=10.0") == "81"`, numeric
`c2=10 -> "81"`, and the existing 35-prime spelling.  It does not assert the six
integrated output transfers, summary deltas, or queue reduction.  Those were
independently verified here, but an integration regression should be added to
prevent a future loader/output-path regression.  The master-table test does include
an integrated six-row assertion and verifies that no `C2=` representation remains
in the built records; its reference-provenance tests also pass.

### Primary/descendant boundary

The N=10 P/D labels are a faithful transcription of the 129 rows actually printed
in the paper's Table VI.  The paper source itself is inconsistent: prose says
`N_orb=8`, `V/U=0.8904`, and 137 operators (line 529), while the table caption says
`N_orb=10`, `V/U=0.9437` (line 648) and the printed table has 129 rows.  The named
values agree with the N=10 Table-II column, so using the caption/N=10 interpretation
is well supported.  The 137-versus-129 coverage discrepancy remains unresolved.

At N<=8 the energy-ordinal transfer is a useful hypothesis generator, not an
independent FFK primary test.  In particular, “no ordinal change observed” is not
equivalent to “no state mixing/crossing occurred”.  The document is otherwise
appropriately cautious about the absent DQCP `K^dagger K` calculation.

## OPE normalization, signs, and fit audit

### Matrix-element normalization

The four low exchanges use the states and prefactors written in the paper appendix:
`1`, `sqrt(3)`, `sqrt(2)`, and `sqrt(15/8)` for S, J, T, and stress.  The common
microscopic density overlap cancels against `<phi|n_00|0>`.  This is enough to
reproduce the selected component magnitudes.  It is not an exact map to the
bootstrap `lambda_19` convention: the target registry correctly leaves that map
as a requirement.

All numerators are wrapped in `abs`.  Therefore these outputs should be called
`|f|` unless an operator-phase convention is separately fixed.  This is harmless
for the present positive paper magnitudes and central charges, but it is not
sufficient for future signed `TTT`, `STT`, or `SSS` comparisons.

### Finite-size convergence and conditioning

The five points are very smooth, and leave-one-size-out linear intercepts are
narrow.  Ordinary linear-regression 95% half-widths from residual noise alone are
approximately `0.00428` (S), `0.00157` (J), `0.00404` (T), and `0.00433`
(stress).  These do not include tuning, source normalization, or model-choice
systematics.

The model-choice sensitivity is larger:

| quantity | linear intercept | quadratic intercept | quadratic - linear | local-only `N=5..8` linear | `N=6..9` linear |
|---|---:|---:|---:|---:|---:|
| `f_phi_phi_S` | `0.235046` | `0.248622` | `+0.013576` | `0.233408` | `0.237437` |
| `f_phi_phi_J` | `0.771306` | `0.774913` | `+0.003607` | `0.770593` | `0.771727` |
| `f_phi_phi_T` | `1.241899` | `1.229004` | `-0.012895` | `1.243334` | `1.239532` |
| stress | `0.170916` | `0.184687` | `+0.013771` | `0.169283` | `0.173368` |

With only five sizes, the quadratic fit has two residual degrees of freedom and
cannot itself be promoted to the answer; its role is to demonstrate that the very
small linear RMSE is not a sufficient systematic-error estimate.  The linear
values are valid reproductions of the paper's fit prescription, not independently
controlled thermodynamic OPE determinations.

The `N=5` stress-tuned coupling is recorded only to five decimal places and no
root-finding script, bracket/derivative, or run metadata is preserved.  The point
does satisfy `Delta_stress=2.999999806`, and omitting it moves the linear intercepts
only to the `N=6..9` values above.  The remote `N=9` CSV also lacks the current run
metadata/schema.  The checkpoint mentions `vu_ope_sensitivity.csv` and related
files, but they are not mirrored locally, so tuning sensitivity cannot be audited
from this workspace.

## Numerical invariants and reproducibility

- Current calibration enforces `Delta_J=2`; stress tuning makes `Delta_stress`
  approximately 3.  These are boundary conditions, not blind validations.
- OPE eigensystem maximum residuals for the retained N=5..9 rows are
  `1.57e-8` through `1.81e-7`; forward/backward magnitude discrepancies are at
  machine precision.  This is adequate for the quoted 3-6 digit comparisons.
- No precision upgrade, eigensolver-seed/subspace sensitivity, or explicit
  `L^2`/`C_2` residual audit is stored.  Near-degenerate high-spectrum labels
  therefore require more than the Hamiltonian residual alone.
- The current Python suite runs **37 tests, all passing**.  These are valuable
  deterministic regression tests, but several assert agreement with already
  generated CSVs/printed rounded values and do not test the physical fit ansatz or
  DQCP primary projection.  The new canonicalization unit test passes; the exact
  six-row downstream transfer/count assertions remain independently checked rather
  than encoded as an integration test.
- The remote checkpoint's 12 spectrum-sector hashes and four OPE CSV hashes are
  present locally, but the hashed remote data files are not.  The reported sector-12
  maximum residual `1.820e-7` is therefore checkpoint evidence, not independently
  reproduced evidence in this review.

## Severity-ranked disagreements

1. **Resolved high -- N=7 representation corruption.** All six `C2=10` states now
   map to `81` in both the FFK atlas and combined master table.  Both independently
   regenerated outputs pass exact row/count/hash checks, and declared
   bootstrap/fuzzy matching is unchanged.
2. **High -- stress issue is mislabeled as an SO(5) component conversion.** The
   computation already follows the paper's Appendix-D Lorentz prefactor; the
   irreconcilable item is Table III.  Preserve both source conventions explicitly
   instead of calling both `paper_unit_2pt`.
3. **Medium -- ordinal transfer is sometimes described too strongly.** Stable
   energy order and integer gaps support candidates but do not prove primaries,
   descendants, or absence of mixing without DQCP `K^dagger K`/overlap evidence.
4. **Medium -- finite-size fit uncertainty is incomplete.** Linear reproduction is
   excellent, but quadratic drift is comparable to or larger than the paper's
   quoted errors for several channels.  No local tuning-sensitivity data are
   available.
5. **Medium -- “strict” symmetry labels lack stored eigen-operator residuals.** Add
   `L^2` and `C_2` variances/residuals, especially in dense or nearly degenerate
   sectors.
6. **Low -- reported OPEs are magnitudes.** Preserve that label now and establish
   phases before implementing signed higher three-point coefficients.
7. **Low -- provenance is uneven.** Regenerate N=7 and preserve the N=5 tuning and
   N=9 run metadata under the locked environment.

## Minimum fixes required for a pass

1. **Completed for the FFK atlas and master table:** canonicalize
   `C2=10.0 -> 81`, rebuild, and test.  A future hardening improvement is to add an
   integrated FFK six-row transfer/summary/queue regression; current integrated
   assertions exist for the master table.
2. Rename the stress normalizations so that Table III literal, Appendix-D/Fig. 9c,
   and Ward-normalized values are separate fields.  State that the likely table
   typo is an inference; do not attribute the factor to SO(5) CG reduction.
3. Keep every N<=8 P/D result explicitly labeled `ordinal-transfer candidate` until
   the DQCP-specific primary projection is available.  Remove or weaken “no channel
   swap” unless a state-fingerprint test is added.
4. Report fit-model and tuning systematics alongside the linear intercept.  At
   minimum preserve the quadratic, LOO, local-only, and omit-N5 diagnostics, and
   mirror the coupling-sensitivity files before making a physical extrapolation
   claim.
5. Store `L^2` and `C_2` eigen-residuals/variances and uniform run metadata for
   N=5..9 inputs.  Re-run N=7 in the locked harness if practical.
6. Label current coefficients as magnitudes and do not claim the unimplemented
   `lambda_TTT`, `lambda_STT`, `lambda_SSS`, or a bootstrap-normalization map.

## Files changed by this review

- Added `dqcp_reproduction/docs/so5_independent_baseline_review_20260901.md`.
- No data, source code, tests, checkpoints, or shared outputs were modified.

## Final integration acceptance (2026-09-02)

This section supersedes the baseline-only statement above that all three remaining
self-couplings were simply “unimplemented.”  The current state is more precise:
`TTT/VVT` has provisional finite-size diagnostics in two CG conventions, while
`STT/VVT` and `SSS/VVT` remain blocked and undetermined.

### 1. DQCP K projection: **PASS, with finite-size-evidence scope**

Independent parsing of
`dqcp_k_projection/results/dqcp_k_retest_queue_classified_n6_n8.csv` finds exactly
171 unique `record_id` rows and the same identifier set as the source retest
queue: 69 at N=6, 50 at N=7, and 52 at N=8.  The classification counts are
49 `K_primary_subspace_supported`, 104 `K_descendant_dominated`, 16
`K_mixed_or_threshold_indeterminate`, and 2
`K_cutoff_sensitive_indeterminate`.  Exactly 169 rows are stable under the
48-to-72-state comparison.  The two sensitive rows are `n6_level_0111` and
`n7_level_0091`.  All rows have a channel ID, positive source and target closure
margins (minimum 1.088164), and the declared non-scalar Wigner--Eckart K2
convention.

The deterministic 171-row/fully-reachable Python queue-coverage test passes.
With the locked Julia project selected explicitly, the Wigner--Eckart and queue
CLI tests pass 7/7.  I did not repeat the expensive ED.  These labels are valid
finite-size K-subspace evidence; they are not proofs of exact CFT primaries.

### 2. Corrected remaining-OPE task: **PASS for labeling; CONDITIONAL/BLOCKED physically**

All four N=5--8 `remaining_ope.csv` artifacts have no `lambda_stt*` or
`lambda_sss*` field.  They expose `s_diagonal_ratio*` and `t_diagonal_ratio*`
fields, select a `density_squared_current_orthogonalized` probe, and carry the
status `TTT_finite_size_provisional_bootstrap_CG_unverified;STT_SSS_not_determined`.
The finite-size summary uses only `*_current_orthogonalized_over_vvt` names.

The registry marks TTT provisional with unresolved trace/isometric normalization,
and marks STT and SSS `blocked_current_orthogonalized_diagnostic_not_OPE`.
`fit_diagnostics.csv` contains TTT rows only; every fit is rejected and every
`bootstrap_lambda19` cell is blank.  Thus the current artifacts make no invalid
bootstrap comparison.  TTT remains **conditional**, and STT/SSS remain
**blocked**, rather than reproduced.

### 3. Synthetic bias and Julia validation: **PASS**

The exact-CG suite passes 13/13 assertions.  Its separate synthetic test sets
`lambda_SJJ=0.4` and verifies in 5/5 assertions that current orthogonalization
returns
`lambda_SXX-(Delta_X/Delta_J)lambda_SJJ`, not `lambda_SXX`.  The artifact suite
passes 111/111 assertions and enforces the corrected schema/status.  This is a
real nonzero-SJJ regression, not merely a zero-contamination limiting case.

### 4. Remote N=10 continuation: **BLOCK**

The blocker conclusion is supported by the continuation records: the original
project-tree hosts time out, while reachable hosts do not combine that mount with
the needed Slurm environment.  Spectrum sectors 13--20 and OPE sectors 4--8 have
no verified completion artifacts.  Therefore no N=10 spectrum merge, N=10 OPE
normalization, or completion claim is admissible.  This is an external
reachability/mount blocker, not a failed local numerical test.

### Final wording audit

The current integration summary
`docs/so5_dqcp_continuation_final_20260902.md` does **not** misstate STT/SSS as
OPE estimates: it calls the sequences `chi_T` and `chi_S` diagnostics and says
explicitly that they are neither estimates nor bounds.  The only remaining
contamination risk is contextual: `results/master_operator_table.csv` retains
`stt_over_vvt` and `sss_over_vvt` rows as **bootstrap target parameters**, and
the earlier portions of this baseline report describe the pre-Task-D state.
Neither may be cited as a reproduced DQCP result.  I found no current artifact or
final-summary sentence that claims otherwise.

Final integration verdict: **CONDITIONAL**.  The local K classification and
corrected diagnostic labeling pass; TTT is provisional, STT/SSS are blocked, and
remote N=10 remains blocked.
