# Preflight review for the extended shell

**GO for fx2 submission.** No material pre-submission blocker identified in the authorized evidence. Blindness preserved.

### Independently verified

| Check | Status |
|---|---|
| All 32 frozen source and metadata hashes | PASS |
| All 11 input tar members, contents, permissions and padding | PASS |
| Independently reconstructed worker and both freeze hashes | PASS |
| `tested.json` and `pins.json` agreement | PASS |
| Trial, reference and audit modules identical to approved filtered versions | PASS |
| Previous approval, ordering proof and receipt bindings | PASS |
| Trial isolation from reference inputs | PASS |

**Frozen commit** `6b7c62c372e9bf2241afd99015e498d332ab2dca`

**Manifest SHA-256** `4146bcf0af8a603ed37213466d85b40b0a62a7d08dc8fc96247a7482b3b872a9`

**Input tar SHA-256** `766f9b41a451a98e2d4cb093272140691fb9cc01375be54b077e6100da324fd3`

### Remaining operational risks

- The 32 GiB production and 52 GiB audit allocations appear plausible. Sparse matrix construction, simultaneous independent representations, and full-width QR workspaces remain the main memory risks. Runtime is unproven.
- The enlarged archive reader streams checksums, while Fernet decryption still materializes complete payloads. The 16 GiB verification allocation appears reasonable.
- The optional dipole upper-edge check is separate from publication. Require its successful authenticated execution before disclosing that diagnostic. Its printed count can reveal a physical classification for a single-size group, so keep that output shielded.
- Python audit hooks provide useful isolation, with limited protection against deliberately adversarial native code. I found no reference-input path or cheating mechanism in the frozen trial implementation.

Git access was restricted, so I relied on the dispatcher's branch verification. I independently checked the authorized bytes using read-only PowerShell and SHA-256 tooling. No scientific code was executed, no remote operations performed, and no files changed.

**This approval covers submission only.** Actual fx2 ciphertext, runtime evidence, raw outcome verification and independent post-test approval remain outstanding.

Slurm reader environment check 30162 completed with one requested task CPU in normal. The earlier fx1 was staged only. The single-size edge check will remain masked until independently verified.
