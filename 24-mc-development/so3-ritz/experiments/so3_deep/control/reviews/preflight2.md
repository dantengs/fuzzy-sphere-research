# Symmetry extension and cluster review

**Verdict — HOLD before launching `cs2`.** One of the two original P0 findings remains partially unresolved. I found no evidence of reference leakage or target-driven selection in the inspected source.

### Preflight findings

| Priority | Status | Finding |
|---|---|---|
| P0 | Partial | Krylov termination, discarded pivots, basis hashes and closure are independently checked. The retained symmetry subspace is still insufficiently verified. |
| P0 | Fixed | Pre-rotation eigenvalues are preserved, adjacent-gap clusters are reconstructed, and truncation and cluster membership are checked. |
| P1 | Improved | Replica spectra are retained, dipole actions are independently reconstructed, and cross-solver disagreements become sealed flags. |

### Remaining launch blocker

`control_replay.py:135–147` independently computes singular values but discards the right singular vectors. It checks the retained dimension and permits a combined symmetry defect below `4.01e-10`, whereas the selection cutoff is `1e-10`.

Consequently, an incorrect retained direction can replace an eligible direction while satisfying both checks. The subsequent Ritz verification would then validate the wrong projected problem.

**Required correction:** Independently reconstruct the eligible right-singular subspace at every depth, compare its projector with the certified extension, and flag ambiguous cutoff crossings. Preserve the existing nesting and closure checks.

### Other findings

- **Dipole diagnostic:** `assess.py:100–108` can skip a distinct first eligible cluster because it filters individual energies using `1e-7` while clustering uses `1e-8`. Select by complete cluster ID and mark ambiguous separation unresolved. This affects the optional diagnostic only.
- **Memory:** Sparse multiplication is partially chunked. Angular actions and simultaneous symmetry images still allocate full-width arrays in `independent.py:162–165,198–200`. Tolerable for the first small group, with measured peak-memory review required before expansion.
- **Flags:** `verified_low_modes` correctly incorporates replay flags before return. The outer `verified=True` remains a workflow-completion indicator.
- **Isolation:** Separate solver payloads, empty producer inputs, authenticated audit dependencies, frozen sources, single-use execution and staged review gates appear consistent.

The verifier is pinned alongside the producers in `campaign.py:63–77`. Correct the remaining P0 before freezing the first numerical group.

**Review scope:** Blind, read-only source inspection. Git access was restricted, so I relied on dispatcher branch verification. No writes, tests, calculations, remote operations, decryption or physical-data inspection occurred. Independent sealed raw-outcome verification remains mandatory after each test wave.

cs2 was resource-only. New cs3 requires full projector equality checks and flags cutoff ambiguity with a second action. The dipole diagnostic uses the first later cluster and does not advance on ambiguous separation.
