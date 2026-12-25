# Stage B / OPE independent code review — 2026-10-25

Scope: `blindpd/stageb.py`, `ope.py`, `ope_exact.py`, `so5.py`; call-site inspection in `run.py`. Read `analysis/BLIND_PD_CODE_HANDOFF_20261025.md` first. No unblinding files/data or prohibited report sections were read. No frozen source/config/result was edited; no formal pipeline was run. The five inspected source files match `CODE_MANIFEST_v0.3.5.sha256` (see `real_vector_check.json`). All Python runs used the frozen interpreter with `-X utf8 -B`.

## Finding 1 — P2: a small omitted weight disables the rigorous OPE error bound

Location: `blindpd/ope_exact.py:328`, **341**, **358–359**. Publication consequence: `blindpd/run.py:282–284`.

`resid` is the squared residual norm, `1 - ||T.T @ z||²`. For `resid <= 1e-8`, line 341 forcibly sets the truncation bound to zero and line 358 calls the row `exact_in_saved_span`, irrespective of the size of the omitted operator image or the retained matrix element. A target residual norm up to `1e-4` is not exact; it can contribute a large relative error. The available rigorous bound `sqrt(resid) * out_img` must not be discarded just because the target's omitted weight is small.

Minimal executable reproduction: `reproduce_findings.py` calls the actual unmodified `recontract_stageb`, mocking only the exported edge/source/basis adapters with a consistent orthonormal toy example. Let `x=e3`, saved target basis `T=(e1,e3)`, `z=sqrt(1-eps²)e1+eps e2`, and `O x=e1+1000 e2`; use `eps=5e-5`, full Gram `G11=1000001`, captured Gram `C11=1`.

- Returned `resid = 2.4999999848063226e-9`.
- Returned matrix element `0.99999999875`; exact element `1.04999999875`.
- Actual absolute error `0.05` (about 5% of the retained value), yet `contraction_status=exact_in_saved_span`, `truncation_bound_me=0`, `truncation_rel_bound=0`.

Real blind baseline impact (gate090): **11 publishable 11ext rows** have `resid > 1e-12` but this zero-bound exact status. All are listed in `gate090_nonzero_residual_exact.csv`. The most consequential row is:

| Field | Value |
|---|---|
| N / sector / insertion / rank | 7 / s1_s1 (11ext) / gamma2 / 2 |
| Source label | 11_KK_C2_5_P1_m2 |
| Target phys_id | N7:C6:L2:P-1:3.533989 |
| retained me | -0.0002843956592625 |
| omitted squared norm | 2.941543564283222e-9 |
| nonzero strict relative bound | **0.012963292310071869 (1.296329%)** |
| nonzero lambda absolute bound | 4.2366185698597545e-5 |
| frozen status | exact_in_saved_span; publishable=True; bound=0 |

The 1.296329% number is an **upper bound, not the actual unknown error**. It exceeds the configured 1% certification limit, so the saved information does not certify this row. `check_real_vector.py` independently reconstructs only the N7 / 11ext / L2 / C2=6 / P=-1 primary (not the pipeline). It confirms `||z-T(T.T z)|| = 5.423599509594804e-5` and direct squared residual `2.9415431640476993e-9`, while the target-basis orthogonality error is `1.94e-14`: this is not floating-point noise.

Impact limit / excluded false claim: **none of these 11 11ext rows is selected as the per-N curve value**; an ordinary integer-sector copy has priority. Thus this audit demonstrates incorrect certification and error metadata in the published row tables, not a changed fitted intercept. The 11ext rows also participate in cross-sector diagnostics. The half-sector `exact_raw_window` rows are not affected by this particular branch.

Suggested correction: for a saved-span contraction with an available image Gram, compute and retain the rigorous bound even for small residuals; determine publishability from that bound. Reserve an exact label for a genuinely exact contraction or a clearly justified numerical-zero test. Use direct residual norms where cancellation matters.

## Finding 2 — P2, latent: missing or NaN image bounds become certified zero relative error

Location: **`blindpd/ope_exact.py:357–359`**, with origins at lines 305, 315 and 341.

The expression `rb = bl / ... if bl > 0 else 0.0` converts `NaN` into `0.0` because `NaN > 0` is false. Consequently `np.isfinite(rb)` passes and a partial-span row is `truncated_certified` even though its bound is missing. This is reachable through the function's supported `imagenorm=None` default and through a supplied Gram with NaN in `G11`; the latter is not rejected by the captured-Gram consistency test.

The same executable reproduction with `eps=.2` returns:

- `target_span_residual=0.040000000000000036`;
- retained `me=0.9797958971132712`, exact `me=200.9797958971133`;
- `truncation_bound_me=NaN`, but `truncation_rel_bound=0.0` and `contraction_status=truncated_certified`.

Both missing-Gram and supplied-NaN-Gram cases reproduce this outcome. This is distinct from Finding 1: it applies at large residuals and needs an explicit finite-bound check.

Real baseline impact limit: gate090 passes `imagenorm` in the driver; its supported Stage B rows have no missing bound fields, and the loaded image-norm input has no missing values. **No observed gate090 row is attributed to this second failure.** It is a fail-open contract defect for missing/nonfinite evidence, not evidence that the current frozen input is corrupt.

Suggested correction: reject or mark uncertified any nonfinite bound before computing `rb`; allow zero only when the bound is finite and exactly zero. Validate finite Gram entries before use.

## Other inspected possibilities

- `stageb_source_order` uses a minimum across gamma2 ranks and does not itself reject ambiguous source assignments. The driver subsequently checks every signed production row and full matched-row counts. No real or synthetic case bypassing those gates was established here, so it is not raised as a finding.
- Source/target identity overlap tolerance and signed diagonal alignment were inspected. No additional independently proven defect was established.
- No new verified defect was found in the reviewed `ope.py` matching logic or `so5.py` representation mapping.

## Reproduction commands and evidence

From any directory (scripts insert the inspected source root explicitly):

```powershell
& 'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\.venv\Scripts\python.exe' -X utf8 -B 'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\ope_stageb\reproduce_findings.py'
& 'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\.venv\Scripts\python.exe' -X utf8 -B 'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\ope_stageb\check_real_vector.py'
```

Outputs: `repro_results.json`, `real_vector_check.json`, `gate090_nonzero_residual_exact.csv`. `inspect_results.py` provides the broader saved-row/missing-value inventory. Scripts write only into this review directory. The diagnostic JSON preserves Python's NaN literal deliberately to show the offending nonfinite value.
