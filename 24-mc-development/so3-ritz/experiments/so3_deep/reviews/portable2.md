# Independent review of the second distribution test

## Verdict — Conditional clearance

**Portable2 passes the available independent technical checks.** I found no evidence of cheating, embedded physical answers, target-dependent root selection, or historical-data access in the reviewed solver.

Full raw-output equivalence remains pending. I would withhold final publication clearance until the following validation gaps are addressed.

### Independently verified

| Check | Result |
|---|---|
| Distribution ZIP | PASS — 29 members, paths, CRCs, SHA-256 and manifest |
| Worktree comparison | PASS — 26 authorized files byte-identical |
| V1 source pins | PASS — all 16 |
| Portable2 job | PASS — recorded job `29718`, completed `0:0`, Python 3.9.25 |
| Both smoke receipts and four scripts | PASS — all six recorded hashes |
| CSV, calibration and matrix digests | PASS — identical across both smoke receipts |
| `bs_check4` calibration | PASS — matches portable2 |
| Frozen source integrity | PASS — all 42 permitted direct comparisons |
| Replay and approval | PASS — five matching raw digests, reconstructed audit digest including `roundoff`, approval and review hashes |

**Distribution SHA-256**

`ffd482892b5743b27b2a1382cab403f8ff217066f762143447075428fadc23be`

**Portable2 receipt SHA-256**

`d68af690476eb67f52d4537d4649a020002af1a696bc7d681f0cf1969e20493a`

### Publication findings

1. **Incomplete provenance enforcement — blocking for automated publication.** `publish_block.py:50–61,169–175` records the job metadata files but never verifies their receipt hashes, script hashes, job identities, completion states or release archive binding. Both portable receipts could identify the same incorrect archive without triggering this check. The current evidence independently passes these comparisons. Enforce them inside the publisher.

2. **Incomplete final CSV verification.** `publish_block.py:66–93` compares vacuum and scalar separation directly against the authenticated reports. It reconstructs the remaining formulas from CSV fields without independently comparing every gap, dimension, status and ratio against those reports. A coordinated substitution outside the smoke sizes could survive validation. Require exact header and field correspondence across all sizes.

3. **Archive membership check is weaker than advertised.** `portable_check2.py:32–42,104–105` checks 28 manifest lines but hardcodes 29 archive entries. It does not enforce unique manifest keys or exact archive membership. I independently verified the actual distribution satisfies those requirements.

4. **Replay enforcement.** `repeat.py:45–53` records whether the original cancellation was reproduced without requiring that Boolean to be true. The available evidence satisfies this condition, and the approved review binds the replay and failure hashes. The enforcement should be explicit.

### Mathematical and raw-output review

The exact contraction correctly requires \(0\le z^TGz<10^{-18}\), using rational arithmetic on the binary floating-point defect. Production Gram reduction rejects negative pivots and checks null-space compatibility with both matrices. Independent global positivity testing remains tolerance-based.

Portable2 correctly reconstructs complete pole rows, including `n`, cost, levels, coefficients and weights, and the audited anchor subset. Its canonical serialization agrees with `publish_block.py:60–61`. The revised checker also covers all CSV fields and legitimate overwrite refusal.

The two output ZIP hashes differ. The CLI uses timestamp-dependent ZIP entries, so this difference alone does not establish a content discrepancy.

**Verification boundary:** I could not independently derive the new pole-row and anchor-point digests from sealed physical payloads. No physical data, decrypted archives, cluster records or synthetic execution logs were accessed. Git and isolated Python execution were restricted, so I relied on dispatcher branch verification and performed read-only, in-memory archive and checksum verification. No scientific code was executed and no files were changed.

Publication now verifies both Slurm and code bindings, the complete distribution member set and all hashes, the actual replay cancellation flag, each dimension column against authenticated values, and the complete pole and anchor digests. The source-locked scientific artifacts and decisions are unchanged.
