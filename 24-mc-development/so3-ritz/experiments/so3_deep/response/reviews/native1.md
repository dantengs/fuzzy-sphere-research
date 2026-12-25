# Post-build independent review of the contact operator

**Recommendation — conditional approval for numerical preflight.** The native implementation passes my blind mathematical and post-build review. One packaging blocker remains.

### Blocking finding

`experiments/so3_deep/response/independent.py` was absent at my final check. It is required by `plan.json:20` and `compare.py:7`. Because `campaign.py:75–78` freezes every module before measurement, the auditor must be present and committed before launch.

### Mathematical and implementation review

| Check | Assessment |
|---|---|
| Pairing signs and normalization | Pass |
| Density shift of \(2U\) | Pass |
| Reconstruction \(X_1=A_1-B\), \(X_2=A_2+K-M-M^\dagger\) | Pass |
| Scalar angular traces at \(t=0,1\) | Pass |
| Contributions beyond the excitation cap | Pass |
| Original Hamiltonian recurrence before insertion replacement | Pass |
| Connected response and local normalization | Pass analytically |
| Filtered variational pencil and monotonicity | Pass analytically |
| Measurement worker input separation | Pass by source inspection |

I found no hard-coded physical targets, reference-spectrum inputs, or result-dependent selection in the measurement implementation.

### Independent build evidence

All four receipt-bound hashes matched on two inspections.

| Artifact | SHA-256 |
|---|---|
| `build.py` | `3ccac3bd98e0eb080fc41b5771d8b01141aad6cccb8804d62d1a25ff643fc948` |
| `response.cpp` | `a41c94d98f03b8a1c8e46d6de28ebeeb6fd37e7a9309b3ec78a2a28b11273846` |
| `orbit.cpp` | `c30c2a0f11834d9618301c58de99f887b59eab8f2d6e6ce8c58c361e9cbe141b` |
| `response.so` | `3cdfe8937506be26e23bd626f0d12a523e2a65961ac2502eaa8cf2dcca49d90d` |

The 165,624-byte ELF is x86-64, identifies GCC 11.5.0, exports both expected entry points, and contains the expected template specializations. I found no imported file, network, or process-execution functions. Compiler settings and the original orbit source hash match the capped build receipt.

### Remaining integrity risks

- `campaign.py:91,126` freezes the common source hashes before adding the anchor commitments. An anchor change between measurement and comparison could reach comparison before retrospective verification rejects it. I recommend checking those commitments before comparison submission.
- The two insertion paths share projection and fermionic-action machinery. The separate explicit verification remains essential.
- Worker isolation depends on reviewed code and Python audit hooks. It does not provide adversarial isolation against arbitrary native code.

**Review boundary.** I relied on the dispatcher's branch verification because Git access was restricted. I independently checked the local source and binary bytes, but could not independently attest the two remote compiler invocations. No scientific code was executed, no physical outputs were accessed, and no files were modified. Numerical correctness and actual worker isolation remain pending preflight evidence.

Before measurement, pin the separate independent numerical module. The comparison snapshot now verifies the preceding measurement manifest against all four anchor commitments, including the job record, approval note, proof and review hash. The approved trial moment files are binding inputs only for a post-seal comparison. The stand-alone check reads matrices on a one-core Slurm step with a 2 GiB limit.
