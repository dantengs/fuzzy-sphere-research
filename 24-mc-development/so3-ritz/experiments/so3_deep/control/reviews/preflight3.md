# All reported ratios and the singular-value threshold

**Verdict — HOLD before freezing `cs3`.** The previous projector blocker is fixed. Two discrepancies with the frozen verification plan remain.

### Remaining defects

| Priority | Finding | Required correction |
|---|---|---|
| P0 | control_audit.py:236–243 (`control_audit.py#L236`) independently compares `DS_J` and `DS_T`, but omits the third reported ratio. Lines 202–205 check only trial-side arithmetic. | Independently reconstruct the third reference ratio and apply the frozen tolerance, including a disagreement flag. |
| P1 | control_replay.py:24–27 (`control_replay.py#L24`) uses a magnitude-scaled comparison for singular values at lines 55 and 67. plan.md:35 (`plan.md#L35`) specifies absolute agreement. | Enforce the stated absolute singular-value tolerance. |

Both corrections should precede launch because the campaign pins the verifier alongside the producers.

### Previously identified issues

- **Projector — fixed.** control_replay.py:133–165 (`control_replay.py#L133`) reconstructs the eligible right-singular subspace with the original strict cutoff, checks nesting and extension projectors, and independently reconstructs eligibility using different operator actions and QR compression.
- **Flags — fixed for projector verification.** Pivot, closure, label-rank, projector and cutoff-ambiguity flags propagate into final low-mode certification. Larger structural discrepancies abort verification.
- **Dipole — fixed for represented candidates.** assess.py:98–113 (`assess.py#L98`) selects the first eligible later cluster by ID. Ambiguous separation produces an inconclusive diagnostic without advancing to another cluster.
- **Chunking — improved.** Angular actions and pre-rotation label projections now use bounded column batches. Full-width output arrays remain allocated.

### Residual risks

Independent Hamiltonian residuals can straddle the acceptance threshold while satisfying the general comparison tolerance. Replica coverage also stops at the highest primary target, potentially below the optional dipole candidate. Neither issue demonstrates an actual numerical failure.

I found no evidence of reference leakage, historical-result inputs or target-driven selection in the inspected sources.

**Review scope:** Blind, static, read-only source inspection. Git access was restricted, so I relied on dispatcher branch verification. No scientific code, calculations, tests, writes, remote operations or decryption occurred. No physical outcomes were inspected. Independent raw-outcome verification remains outstanding for the first launched group.

cs3 was resource-only. cs4 adds direct comparison of the third reference ratio, absolute singular-value checks, threshold-crossing flags and repeated-spectrum coverage of a possible dipole branch.
