# Independent preflight of the frozen N 3 and 4 inputs

**GO for `pc1` — blinded N=3/4 validation only.** I found no material submission blocker or evidence of target injection.

### Independent verification

| Check | Verdict |
|---|---|
| All 26 frozen source hashes | PASS |
| All 15 input archive members, permissions and contents | PASS |
| All three independently reconstructed freeze pins | PASS |
| Native library digest, ELF architecture and exported ABI | PASS |
| Separate stream and explicit worker inputs | PASS |
| Analytic construction and unrestricted outer Hamiltonian insertions | PASS — static review |
| Independent reconstruction and mandatory verification counts | PASS |
| Cross-leg sensitivity flags and Galerkin threshold agreement | PASS |
| Subsequent approval and release gates | PASS — static review |

The previously identified reconstruction concerns are resolved in the frozen source. Both implementations agree on the prescribed comparison logic. The independent generalized eigensolve retains the primary metric projector, which limits independence near rank cutoffs.

### Verified evidence

- **Commit** `ada94c36c82dbb02bc91c2b803b52205f9e93df9`
- **Manifest SHA-256** `2de37e3eaa58f709e403abcad91e730c63c31c3f4bd921cf9d40e289c4ce39c0`
- **Input archive SHA-256** `66798e498979336e36979833bc0db34bb5f15644f5ed22c94299fb0fac76c170`
- **Native library SHA-256** `5a7bca18f04b75d2a2a9e73d46280375fb3528a8f463c90f94a7a156cb1d0639`

All 32 inspected source and technical evidence files remained byte-identical at final recheck.

**Remaining limitations.** Git execution was restricted, so I relied on dispatcher branch verification. The ABI receipt documents loading without numerical invocation. Scheduler authenticity, actual execution and independent sealed raw-output verification remain outstanding. `proof.py` authenticates the assessment digest but does not itself independently recompute every numerical claim.

**Hold N≥5 pending successful `pc_check1` and independent post-test review.**

Blindness preserved. No scientific execution, physical results access, decryption, remote operations, submissions or writes occurred. 尚未进行真实数据核验。
