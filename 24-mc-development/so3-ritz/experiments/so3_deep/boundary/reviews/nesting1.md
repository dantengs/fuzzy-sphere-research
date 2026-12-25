# Post-run verification hold for the first group

**Verdict — HOLD `zd1` pending one additional blind verification.** The provenance checks passed. I found a gap in enforcement of the frozen numerical acceptance rules.

### Findings

- **Blocking.** [evaluate.py:173–181](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/evaluate.py#L173) compares `split` against `inside` only. [plan.md:19](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/plan.md#L19) also requires comparison against the original parent. Separate tolerated increases can accumulate beyond the prescribed stopping threshold. Check both comparisons against the authenticated sealed rows before expansion.
- **Publication check.** [check_rows.py:175–217](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/check_rows.py#L175) independently verifies Ritz roots, coefficients and signed variances, but does not reconstruct the new derived estimates or diagnostic flags. [proof.py:119–123](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/proof.py#L119) checks their structural coverage and digest. Independent reconstruction remains advisable before release.

### Evidence verified

- All 38 pinned text sources, both stage manifests and records, all four reconstructed freezes and receipts matched.
- Independently reconstructed the audit input archive digest successfully.
- Both trial legs and the explicit control had empty input maps. The audit consumed exactly their authenticated inputs.
- Reviewed the native boundary action, independent explicit construction, contact controls, matrix comparisons and generalized eigenvalue verifier. No evidence of target substitution, reference leakage or selective omission was found.

| Job | Slurm ID | Peak KiB | Status |
|---|---:|---:|---|
| Trial A | 31045 | 77,052 | Completed |
| Trial B | 31046 | 79,668 | Completed |
| Explicit | 31047 | 88,720 | Completed |
| Audit | 31051 | 98,888 | Completed |

All recorded exits were successful, with ample memory headroom. Host load was unavailable.

Proof SHA-256 `4386117dd1267b0f4534a281d9f017fdd1e711c119db1a25725e019842563273`

**Limitations.** Git verification relied on the dispatcher. The sandbox prevented independent native-library hashing. I cross-checked the supplied ciphertext verification evidence without reopening archives or decrypting anything. Raw numerical outcomes were not independently inspected.

Preserve both seals and obtain the missing nesting check through a separate blind verifier. No production rerun is indicated by this review. No files were changed.

The original sealed outputs have not been changed. A separate [reconstruction](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/check_nested.py) now requires the direct bound against the parent for every augmentation, including the split one, as well as the split-versus-inside bound. Any increase above the diagnostic threshold also needs an existing flag. This supplement also verifies the derived ratios, threshold, gap, variance, rank and sensitivity labels. An independent clearance of its authenticated outcome is required before expanding.
