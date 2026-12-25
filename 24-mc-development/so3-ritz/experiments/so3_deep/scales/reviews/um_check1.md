# Blinded independent review of um_check1

**UM blind audit — CLEAR to proceed to the next sealed validation group.** No blocking implementation defect, evidence mismatch, or indication of cheating was found.

| Check | Status |
|---|---|
| 20 pinned sources and both native library hashes | PASS |
| Six tar archives, exact membership and permissions | PASS |
| Five job IDs, freeze records, receipts and ciphertext hashes | PASS |
| Execution order and isolation of V2 inputs | PASS |
| Independently reconstructed matrix-gate digest | PASS |
| G, B, K construction, residual formulas and replay logic | PASS by source review |

**Evidence SHA-256** for um_check1.json
`0c5d182526ba5948d2c10c5c1c600afcc6e523336f2b370b64a97a3461ab9fa4`

Two limitations remain relevant.

- At N=8, both trace reconstructions share the fourth-moment implementation. Independent explicit verification covers N=6 and 7, as preregistered.
- The audit stores relative residuals for both retained roots. Publication should restrict the reported calibration ratio to the lowest root, following the frozen plan.

Git and Python execution were unavailable. I relied on the dispatcher's branch verification and independently checked the authorized archive bytes using read-only tooling. The authenticated plaintext replay remains dispatcher-verified. I did not decrypt or independently recompute physical outcomes.

Blindness preserved. No writes, scientific execution, or cluster operations performed. Clearance covers continued blind validation only.

The study reads solely the index-zero roots for both calibrations and their normalized residuals. The complete underlying archive keeps the higher roots as a diagnostic.
