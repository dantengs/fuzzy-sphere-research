# Final-vector and replay residual checks

**Verdict — HOLD before freezing `cs4`.** Both defects identified in `preflight3.md` are fixed. One residual-verification gap remains.

| Check | Status |
|---|---|
| Absolute singular-value tolerance | PASS |
| All three independent reference ratios | PASS |
| Reference residual sensitivity flags | PASS |
| Replica coverage through the dipole candidate cluster | PASS |
| Stage and verifier source pinning | PASS |
| Archived trial-state threshold crossings | INCOMPLETE |

**Remaining defect.** control_audit.py:70–76 (`control_audit.py#L70`) checks the archived trial Hamiltonian residual against the general comparison tolerance without checking whether it crosses the acceptance threshold. control_replay.py:178–190 (`control_replay.py#L178`) checks that threshold on reconstructed vectors, whose agreement with the archived vectors is tolerance-based. Consequently, an archived-state crossing can escape sensitivity reporting. Symmetry crossings can instead abort verification before a flag is retained.

Apply the existing threshold comparison directly to each archived target vector and propagate sensitivity flags into `verified_low_modes`. This requires no new physical criterion.

The campaign pins the verifier alongside the producers, so I recommend correcting this before submission.

**Review scope:** Blind, static, read-only source inspection. Git access was restricted, so I relied on dispatcher branch verification. No calculations, tests, writes, remote operations, decryption or physical-result inspection occurred. Raw-outcome verification remains outstanding.

cs4 only reserved a unique resource preflight directory. Before submitting cs5 we added separate residual flags for every archived target and reconstructed vector and checked all reference label crossings.
