# Independent review of the failed blinded pilot

**Independent review verdict — retain the failed pilot. The proposed correction is mathematically justified for a blinded replay, but roundoff remains an unconfirmed diagnosis. Do not advance to the next wave yet.**

### Evidence verified

| Check | Finding |
|---|---|
| Producer jobs 29647–29651 | All five recorded as completed with zero exit codes |
| Audit job 29653 | Failed with exit code 1 |
| Both input TARs | All 36 members verified against manifests and object hashes |
| Producer sealed TAR | All 23 members verified, including five ciphertexts, receipts, freezes and verification markers |
| Audit dependencies | All five producer identities and receipt chains match |
| Failure receipt | Independently reconstructed SHA-256 matches the recorded receipt |

Verified producer archive SHA-256:

`8892f8749009dc4f8ec777c86c5daec06ededbe493551a3c66ec59e149bbee9e`

Frozen `block_audit.py` SHA-256:

`e6a506e5757f0900aa1f698646a3b00e9d42acd99a238bd7b9f960a599e5db87`

The producer and audit snapshots differ in their recorded source inventory only by the addition of the producer record.

### Failure diagnosis

The frozen source confirms the traceback through lines 302, 146 and 17. Line 96 converts the rational Gram matrix to binary64. Line 146 evaluates the squared defect norm in that converted metric.

The prescribed basis has exact null directions. Consequently, a defect can have substantial redundant-coordinate components while representing a physically negligible vector. Floating-point conversion and contraction can destroy the cancellation required by the exact Gram matrix.

**The proposed mechanism is credible. The traceback alone cannot distinguish it from a genuine projection defect or nonfinite arithmetic.**

### Required replay safeguards

1. Preserve the original rational Gram matrix. Convert each finite binary64 defect component exactly using `Fraction.from_float(float(x))`.
2. Require the exact quadratic form to satisfy \(0\le d^\mathsf{T}Gd<10^{-18}\), using a rational threshold. Reject negative values and nonfinite inputs.
3. Evaluate the original floating-point predicate alongside the corrected predicate on identical defects. Preserve both outcomes under seal. Require reproduction of the original failure before attributing it to roundoff.
4. Retain every original rank, conditioning, normalization, residual, weight, calibration and independent-matrix check. Apply the correction uniformly across all sizes, spaces and roots.
5. Independently verify exact Gram positivity and null-space compatibility with the Hamiltonian. An exact Schur-complement distance using independent spanning columns would provide a stronger membership cross-check.

### Replay integrity and cheating risks

- **Raw-hash compatibility:** Frozen `block_worker.py:75` embeds the logical job label in `result.json`. Preserve those five labels while changing stage directories, scheduler IDs and attempt identities.
- **Cross-wave comparison:** The failed audit never reached its final digest-report writer. A dedicated blinded verifier must authenticate both sets of producer receipts and compare all five original and replayed `result.json` byte hashes. Ciphertext hashes cannot establish this equality.
- **Source changes:** Predeclare the permitted audit-only differences. Keep solver, reference implementations and case inputs byte-identical. Do not weaken the existing source-consistency gate globally.
- **Coverage:** Include synthetic redundant-column fixtures, genuine outside-space defects, threshold equality and neighboring cases, indefinite metrics, and nonfinite inputs. Preserve every failure without selective reruns.

I found no evidence of target injection or cross-feeding in the frozen producer inputs.

### Verification limits

The failed audit’s local `sealed.tar` and `receipts.json` were absent. Its ciphertext and traceback authentication therefore remain dependent on the dispatcher’s evidence. **Raw numerical outcomes remain independently unverified.**

Git and isolated Python execution were unavailable, so I relied on the authorized dispatcher branch verification and independently checked the permitted byte streams using read-only SHA-256 and TAR tooling. No project code was executed, no physical data opened, and no files modified.

Dispatcher follow-up. The subsequent replay used unchanged solver and validation snapshots, distinct scheduling identities and the same logical labels. See proofs/repeat.json for a bound comparison of the five payloads, together with the result of the original predicate.
