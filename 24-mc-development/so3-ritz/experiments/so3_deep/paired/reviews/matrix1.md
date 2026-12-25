# First matrix fixture and preflight review

## Verdict

**matrix1 — PASS for the synthetic fixture and receipt integrity.**
**qc2 — HOLD pending two remaining verification gaps.**

I completed the independent review without accessing physical outcomes, executing scientific code, loading native libraries, or modifying files.

### Independently verified evidence

| Item | Verification |
|---|---|
| Source commit recorded | `89f7f6d9d95a39498d9eb16e79ba19201edfbc72` |
| Slurm job recorded | `31121` |
| Exit code | `0` |
| Source SHA-256 | All 11 matched |
| Reconstructed launch payload | 138,310 bytes, exact SHA-256 match |
| Launch command | Exact match |
| Reported verification calls | 1,032, consistent with control flow |
| Reported negative tests | 21, consistent with source |
| Native build | Builder, both C++ sources and library hashes matched |

Independently recomputed SHA-256 digests:

```text
matrix1.json
3d7da1e90f56c5f3a26641c12e4a41ba2d1c9892c6b09c7549ce81150d086d46

Launch payload
ab678f447b551ba19cb2b552bdf637a289da25c4597d7442e4e72f73f6c0278b

paired.so
860d48214b7fe4eac8b38a718a2669d106813479b6486fb885eead44a1c33aef
```

### Resolution of numerical1 findings

| Original finding | Current assessment |
|---|---|
| Independent reverse reconstruction and uncertainty | Implemented, with a remaining sensitivity gap |
| Frozen producer metadata binding | Resolved in source |
| Extended-precision deflation | Resolved for norms, profiles and sampled blocks |
| Complete diagnostic reconstruction | Resolved in source and covered by synthetic mutations |

The revised sampling law, shared deletion identities, generalized Ritz verification, covariance propagation and configuration wiring are mathematically consistent on inspection.

### Remaining blockers

**1. Coordinated deletion and uncertainty corruption remains insufficiently tested.**

paired_audit.py (`paired_audit.py#L145`) compares independently reconstructed uncertainties with an absolute tolerance floor of `2e-6`. It separately reconstructs detailed statistics from archived deletion energies.

A coordinated alteration of sufficiently small deletion differences and their corresponding statistics can therefore satisfy both comparisons while changing a zero-scatter classification or numerical-floor decision. The producer's exact callback replay provides additional protection, but matrix1 does not exercise this coordinated corruption scenario.

**Remedy:** Add a synthetic constant-ensemble case with coordinated deletion and uncertainty mutations. Require rejection, including when the mutation changes eligibility flags. Independently verify decision-sensitive scatter against reconstructed observations.

**2. The deterministic reference total lacks exact deflation enforcement.**

check_draw.py (`check_draw.py#L389`) checks inactive directions exactly in individual reference blocks, but checks the separately archived total using approximate matrix comparisons. paired_audit.py (`paired_audit.py#L259`) then uses that archived total directly for population Ritz solves.

A small positive perturbation in a deflated metric direction can pass the matrix tolerance and introduce a spurious retained direction.

**Remedy:** Require exact zero rows and columns for inactive directions in the declared total. Independently solve the reconstructed population matrices and compare ranks, flags and roots against the archived-total solves.

### Evidence limitations

- Matrix1 uses copied synthetic matrices for reverse replay. It does not exercise the complete native or explicit production pipelines.
- The receipt contains a nonempty stderr digest. Its contents were unavailable under the review restrictions.
- The receipt is internally consistent. Independent scheduler authentication was unavailable.
- The current campaign does not mechanically bind qc2 authorization to the matrix1 receipt and its independent approval. I recommend adding that binding.
- Git commands were restricted, so branch and ancestry verification relied on the dispatcher's confirmation.

I found no evidence of outcome-dependent selection or reference-data ingestion in the trial code. The two findings are prospective verification vulnerabilities, not evidence of misconduct.

**Recommendation:** Preserve matrix1 as a successful synthetic test. Address both blockers and obtain a fresh independently reviewed synthetic receipt before qc2. Real-data verification remains pending.

The physical workers for qc2 were never submitted. The two prospective gaps are addressed before any measurement. Standard error of the Slurm driver is hashed separately from worker output. Slurm queue-status messages can be present.
