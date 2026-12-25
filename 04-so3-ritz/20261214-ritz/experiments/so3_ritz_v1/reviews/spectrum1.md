# Independent review of spectrum1

## Verdict — conditional PASS

`spectrum1` passes independent archive-integrity and blind-source review. I found no evidence of embedded physical results, hard-coded spectral answers, result substitution, or selective size handling. I recommend retaining this release unchanged and addressing the limitations below in a separate distribution.

### Verification

| Check | Result |
|---|---|
| ZIP SHA-256 | PASS |
| All 21 archive entries, CRCs and SHA-256 hashes | PASS |
| Extracted files and `SHA256SUMS` | PASS |
| All 16 solver files against `build3` | PASS |
| Both calibration modules against `dimfixture1` | PASS |
| Six captured stdout/stderr streams | PASS |
| Six manufactured test names and raw outcomes | PASS |
| Version, CSV labels, units and documentation links | PASS |

Verified archive SHA-256

`ca321900f46768e2aee9893e9fc85fed1e44902906dac0dc08edbc282a63a50c`

The mathematical implementation is consistent with the supplied definitions on static review. This includes the projected Hamiltonian, exact rank criterion, ordered scalar separation, same-depth vacuum subtraction, calibration ratios and missing-root propagation. Protected dimensions enter downstream calibration only.

### Findings requiring attention

1. **CLI isolation is incomplete.** dimensions.py（原路径 `so3_dimensions/dimensions.py`） permits a sibling-directory solver fallback. An incomplete extracted package could silently load another solver. Require the bundled solver in distribution mode and verify its origin.

2. **Packaging safeguards disappear under Python optimization.** pack_spectrum.py（原路径 `experiments/so3_ritz_v1/pack_spectrum.py`） relies on `assert`, including its optimization guard. Replace integrity and acceptance assertions with explicit exceptions.

3. **Calibration test coverage is incomplete.** The raw evidence confirms six manufactured solver tests, solver version and dimensions help. It does not establish end-to-end execution of the packaged calibration CLI. Add synthetic integration tests covering valid, missing, nonpositive and corrupted inputs.

4. **Portability has limits.** Hard-link support is documented. Extremely large rational strings may encounter Python integer-conversion limits in verify_dimensions.py（原路径 `so3_dimensions/verify_dimensions.py`）. Cross-platform execution remains unverified.

5. **Completion labeling could mislead.** dimensions.py（原路径 `so3_dimensions/dimensions.py`） prints `CONDITIONAL` even when rows contain missing estimates. Use a neutral completion label and preserve the existing per-row statuses.

**Review boundaries:** Git queries were restricted, so I relied on the dispatcher's authorized branch verification. I independently inspected the release bytes and synthetic transcripts without executing project code, writing files, accessing network resources or opening physical results. No real-data or physical numerical verification was performed.

The subsequent distribution enforces solver origin and checksums, a neutral CLI status, explicit packaging safeguards and further tests. The real CLI is exercised independently in the block workflow.
