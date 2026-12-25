# Blinded independent review of cs_check9

**Technical review passed. I recommend clearing `cs_check9` to proceed to the next blinded group**, subject to the dispatcher's required live verification and formal approval.

### Independent findings

| Check | Status |
|---|---|
| Frozen source and configuration hashes | All 19 matched |
| Ordered replay supplement | All seven bound files matched |
| Input archives | Exact membership and byte content verified |
| Sealed archives | Checksums, membership, permissions, receipts and ciphertext integrity verified |
| Job provenance | All five records consistent, with audit execution following producer completion |
| Quadrupole correction | Source implementation and recorded unchanged-output hashes consistent |

**The ordered-coverage concern is resolved within the authenticated replay's scope.** `check_order.py:20–53` checks the retained pre-rotation spectrum against the replica and requires agreement with the recorded coverage decisions, including the optional diagnostic when retained.

The independent Hamiltonian implementations, symmetry checks, Krylov reconstruction and full quadrupole verification are consistent with the frozen definitions. I found no evidence of fabrication, reference leakage or outcome-dependent selection.

### Remaining integrity risk

`campaign.py:82–94,136–144` does not directly enforce the supplemental replay. The publication wrapper does enforce it. Retain the dispatcher's live replay requirement and bind the ordered receipt digest into the formal review.

### Verified SHA-256 evidence

- Ordered receipt — `0a2114a7b8ad948864f14d61e367b75f28673b2cfa6e568a62ff93892cbcaffc`
- Audit proof — `6c158e126848c4eb44be11058876775ecf5b31ea88ae6da59a7bfcfcc324b1f8`
- Quadrupole proof — `c5567a4ddb7e30cdfe0aed67fdf9f39f363f1d8582eb7696eef25721425440cc`

**Scope limitation:** Git and isolated Python execution were restricted. I relied on dispatcher branch verification and independently checked archive bytes using read-only in-memory tooling. Remote authentication, raw-state numerical residuals and live replay remain attributable to the sealed audit and dispatcher. I performed no decryption, scientific execution, remote access or writes. Blindness was maintained throughout.

The authenticated pre-rotation spectrum replay passed. Its ordered scan, sorted and original post-rotation scans give identical counts and coverage decisions for the main and all reported optional comparisons. Supplement SHA-256 0a2114a7b8ad948864f14d61e367b75f28673b2cfa6e568a62ff93892cbcaffc binds the recorded checks and the source of the supplemental reader.

The dispatcher requires a fresh live replay plus this supplement hash before launching the next numerical group. This extra review is outside the source snapshot of the original solvers and does not modify any of them.
