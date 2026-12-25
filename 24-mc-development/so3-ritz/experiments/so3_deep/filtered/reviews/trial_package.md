# Independent audit of the standalone trial package

**Verdict — PASS for release2 packaging and static CLI review.** No evidence of embedded results, reference-spectrum inputs, or outcome-dependent tuning.

- Independently verified both ZIPs are byte-identical, with SHA-256 `4224ff6071bc5c884b7d983f51162d88546667f70017330590b6e01c561a486c`.
- Verified all seven members, CRCs, file permissions, archive structure, source-byte equality, and reconstructed `SHA256SUMS`. No data, ED reference solver, MC inputs, or additional payloads.
- Independently reconstructed all four packaging-test stdout/stderr hashes. They match the release2 receipt. Release1 remains unaccepted.
- Confirmed common-vacuum subtraction, \(2s/j\), \(3s/t\), \(2t/(3j)\), residual-column ordering, requested versus actual depths, missing scalar handling, and `TRIAL_ONLY` labeling.

**Minor findings**

- `trial.py:49` uses ordinary `zip`, which silently truncates unequal sector histories. Explicit length validation would prevent incomplete CSV export.
- `trial.py:77` permits a repository-source fallback if packaged `neutral.py` is missing. A standalone release should fail closed and verify its manifest before importing.
- `trial.py:24` additionally suppresses the scale ratio for nonpositive \(t\). Document this stricter condition.

**Verification limits** — Git access was restricted, so I relied on dispatcher branch verification. Test exit codes are receipt-bound. I did not execute tests or scientific code, inspect physical data, or independently verify numerical convergence. The packaging checks establish CLI argument handling and archive integrity only.
