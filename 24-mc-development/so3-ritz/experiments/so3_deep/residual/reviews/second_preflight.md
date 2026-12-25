# Independent gate and exact replay review

## Independent blind preflight — HOLD rs2

The mathematical implementation passes static review. The revised verification addresses all three original findings, but gaps remain in strict staging and independent certification. I recommend resolving them before freezing rs2, since the campaign locks the verification code across groups.

| Original finding | Disposition |
|---|---|
| Independent explicit tolerances | **PASS** |
| Strict staging order | **PARTIAL** |
| Independent reconstruction of signed squares and derived quantities | **PARTIAL** |

### Remaining blocking findings

**1. Matrix-gate authentication occurs too late.**

Campaign lines 97–111 (`campaign.py#L97`) require a completed matrix-validation job and matching planned cases. However, authentication of the gate's actual `verified` payload and its exact input hashes occurs in proof.py lines 69–75 (`proof.py#L69`), after V2 staging.

Require this authenticated comparison before permitting the V2 verifier to start. Bind the gate's actual frozen input links to the current production receipts.

**2. Cross-group V2 access remains possible.**

plan.json lines 181–201 (`plan.json#L181`) includes the complete `bmp` file for the first group. This also stages N=7 and N=8 before their respective matrix gate. norm_audit.py lines 212–220 (`norm_audit.py#L212`) filters sizes only after parsing.

Production workers remain isolated. Strict per-size staging requires authenticated, size-restricted verifier inputs.

**3. The independent replay cannot certify every signed square.**

reconstruct.py lines 16–21 (`reconstruct.py#L16`) use an absolute comparison floor of \(10^{-80}\). Opposite signs sufficiently close to zero can therefore pass. This matters because preserving signed values is an explicit requirement.

Use an independent exact-rational fallback for cancellation-sensitive cases and verify the correctly rounded signed output.

The replay also omits independent enforcement of the stream-agreement and sensitivity-budget rejection rules in norm_audit.py lines 146–157 (`norm_audit.py#L146`). Add those checks and require exact assessment-size coverage before issuing proof.

### Corrections verified

- Both streams independently satisfy the prescribed explicit-comparison condition in the source logic, separately from the sensitivity budget.
- A distinct matrix-only Slurm stage exists with empty V2 inputs.
- The authenticated replay reconstructs all six scalar spaces, every retained root, all three applicable quadratic forms, sensitivity, classification, gaps, residuals and ratios using a separate contraction order.
- The C++ full-action construction and explicit determinant calculation remain mathematically consistent by inspection.

I found no embedded physical answers, target-dependent selection, or intentional leakage in the reviewed implementation.

### Verification limits

Git and source-hashing commands were unavailable, so I relied on the dispatcher's branch verification. This was a code-only review. No scientific execution, physical data access, decryption, cluster operations or writes occurred. Raw outcomes remain unverified.

**Disposition:** Withhold rs2 campaign clearance and subsequent group certification pending the corrections above and another independent source review.

All groups now align with complete V2 input archive boundaries. The dispatcher verifies the gate plaintext, receipts and exact provenance before the next input can be staged. Every replayed signed square is recomputed as an exact rational and checked against the binary64 encoding, including signed zero.
