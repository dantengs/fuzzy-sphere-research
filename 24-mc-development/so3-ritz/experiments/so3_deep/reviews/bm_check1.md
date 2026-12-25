# Blinded independent review of bm_check1

**BM wave cleared for the next stage within the authorized blind-review scope.** No blocking implementation defect, unauthorized selection, hard-coded spectral target, or evidence substitution was found.

### Independent verification

| Check | Status |
|---|---|
| Frozen plan, source pins and prior approval linkage | PASS |
| Both input TARs and sealed TARs, exact membership and SHA-256 | PASS |
| All six freezes, receipts, ciphertext hashes and verification markers | PASS |
| Released ZIP, 21 members, CRC and SHA-256 | PASS |
| Producer-to-auditor input binding | PASS |
| Independent reconstruction of audit digest | PASS |
| Mathematical and implementation review | PASS |

Jobs 29712–29716 and 29730 have consistent completion records and successful exit codes.

**Reconstructed audit SHA-256**
`439a6ef642909c3c15b5aace95485db21050e228047667d13e0cb856428adbfe`

**Proof SHA-256**
`7d0e172a422b19364dafcc2b51344f1bb6c25d6f476c50802eda07c3796c390d`

### Mathematical findings

- Exact Gram pivot positivity and null-space consistency are enforced in `ritz.py`.
- The independent audit preserves the strict rational contraction criterion \(0\leq z^\mathsf{T}Gz<10^{-18}\). The technical `roundoff` counter is included correctly in the reconstructed digest.
- Symmetry, descendant identities, structural ranks, spectral weights, projected residuals and calibration checks follow the frozen definitions.

### Remaining limitations

- N=6 has independent explicit-shell verification. N=7 and 8 share transition and rotation machinery between the two scalar contraction paths.
- The audit's general matrix positivity check uses floating-point tolerances. Exact Gram elimination is performed by the producer.
- Remote authentication and plaintext spectral verification remain dependent on the dispatcher and sealed auditor. I independently verified ciphertext and evidence bindings without decryption.
- Git execution was restricted, so I relied on dispatcher branch verification. Archive checks used read-only, in-memory byte processing.

Blindness was maintained. No scientific code was executed, no files were modified, and no physical outcomes were inspected.
