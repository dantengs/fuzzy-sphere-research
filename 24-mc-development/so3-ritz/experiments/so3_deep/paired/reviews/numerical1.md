# Independent review before real measurements

**Preflight verdict — conditional hold.** The paired estimator is mathematically coherent across N=3–12. I found no definite orbit-sign, projection-normalization, matrix-shape or sampling-law error. Two verification gaps warrant correction before launch.

| Priority | Finding |
|---|---|
| **Blocker** | `check_draw.py:706–707` permits absolute matrix discrepancies of \(2\times10^{-8}\), potentially larger than retained weak metric directions. `paired_audit.py:134–159` subsequently solves the trial matrices and derives uncertainty from archived energies. Independently rebuild and solve the sampled matrices from reverse contractions, comparing ranks, roots and jackknife uncertainty. Require exact agreement between stored blocks and their stored component sums. |
| **Blocker** | `paired_audit.py:238–243` accepts `meta` without validating its contents against frozen source hashes. The advertised source-binding check needs enforcement here or demonstrably in the separate proof harness. |
| **Important** | `check_draw.py:287` uses a binary64 cutoff literal, while native deflation uses extended precision. Explicit norms are downcast in `paired_worker.py:57–58`. Preserve activity masks before conversion, use an identical extended-precision cutoff and require exactly zero deflated columns and subsequent chain lengths. |
| **Important** | `paired_audit.py:166–173` checks selected diagnostic fields only. Validate the complete archived diagnostics, particularly threshold margins, asymmetry and separation statistics. |

**Checks that agree**

- The 02/31 orbit ordering, CAR conventions, two-node trace, complete right insertion and reverse contraction orientation are consistent.
- The explicit positive-charge J construction agrees with the doubled raw metric and \(8/25\) projected Gram normalization.
- Depth-major widths, packed-array shapes, integer sampling, unsupported-pattern denominators, shared-vacuum covariance and callback coverage agree with the plan.
- No reference-data ingestion or outcome-dependent selection was evident in the trial source. Above N=6, both orientations share the native recurrence and rotation kernel, limiting implementation independence.

**Recommended blind tests:** synthetic weak-mode perturbations, cutoff-boundary deflation, transposed nonsymmetric insertions, corrupted low words, inconsistent source metadata and coordinated deletion-value/uncertainty corruption. Require rejection before proceeding.

All requested numerical sources were reviewed read-only. Branch verification relied on the dispatcher. The checksum utility could not start, and its approval request failed, so I could not independently confirm the native binary digest. No calculations, tests, physical data access or filesystem changes occurred. Numerical and raw-outcome verification remain pending.

The dispatching agent confirmed the pinned paired.so hash. Input qc1 was tested against the scheduler only, and was retired before submission. The separate authenticated reader already matched the metadata to the exact producer whitelist. This check is also added before the comparison in the revised worker.
