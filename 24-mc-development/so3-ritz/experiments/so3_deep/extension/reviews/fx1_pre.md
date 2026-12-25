# Archive the first extension preflight

**HOLD fx1 as frozen.** The N=8 numerical inputs pass independent review. I found one material submission blocker.

### Submission blocker

extension/campaign.py:159–162 (`campaign.py#L159`) invokes the previous filtered group's live verification during submission. Both filtered/proof.py:174–178 (`proof.py#L174`) and filtered/check_order.py:73–84 (`check_order.py#L73`) execute authenticated archive processing directly through SSH, without Slurm.

This conflicts with the compute-node requirement in extension/plan.md:14 (`plan.md#L14`). Route both verification operations through the approved Slurm reader while preserving the existing approval gate. Re-freeze the revised coordinator before submission.

### Independent checks

| Check | Status |
|---|---|
| All 30 manifest source hashes | PASS |
| All 11 input archive members, metadata and payloads | PASS |
| Three module groups identical to approved filtered sources | PASS |
| Both freeze digests independently reconstructed | PASS |
| Prior approval, ordered verification and receipt bindings | PASS |
| Trial/reference isolation and absence of reference inputs to trial | PASS |
| Audit wiring, independent seeds and same-node replay | PASS |

No evidence of target injection, reference-state reuse, or outcome-dependent selection was found.

**Resource assessment.** No obvious unavoidable failure under the requested 32/52 GiB limits. The largest risks are simultaneous sparse operator storage during replay, dense QR temporaries, and whole-buffer Fernet processing. The separate 16 GiB archive reader appears reasonable. Runtime and peak memory remain unverified at N=8.

**Additional audit issue.** The optional dipole diagnostic checks label cleanliness through the lowest candidate energy plus tolerance, while replica coverage extends through the entire candidate cluster. assess.py:115–123 (`assess.py#L115`) and control_audit.py:243–252 (`control_audit.py#L243`) should enforce consistent whole-cluster coverage before certifying that diagnostic.

### Verified evidence

- Commit `c19c201bf41f26fa08f1385624de67e29d5e3635`
- Manifest SHA-256 `e77192a7ad11a68b48f4b5072725a22c506c385aa75f641a3628aad27e6af5d5`
- Input tar SHA-256 `3ce3a3bc5513b00bcf146d4884542d5819955f89a7b790d643f7bb0812af168c`

Git execution was restricted, so I relied on the dispatcher's branch verification. I independently checked the authorized working files and archive bytes. No scientific code, remote operations, writes, decryption or physical-data inspection occurred. **尚未进行真实数据核验。**

No fx1 numerical jobs were submitted. The fx1 staging check used the earlier limited reader for the preceding group. Starting from fx2, both precondition checks run in a Slurm step as well. The optional upper-edge test is enforced separately by study/check_edges.py without changing any artifact.
