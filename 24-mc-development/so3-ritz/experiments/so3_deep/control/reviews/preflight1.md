# Second source review before submitting small controls

**Verdict — HOLD before launch.** Both solver implementations appear mathematically consistent. I found no reference leakage, historical inputs, or target-driven root selection. Three verification gaps remain.

| Priority | Finding |
|---|---|
| **P0** | `control_audit.py:46–75` trusts the reported Krylov closure residual and does not independently reconstruct termination, discarded pivots or intermediate subspaces. Closure can override the drift requirement in `assess.py:51–56`. |
| **P0** | `control_audit.py:113–118` accepts supplied cluster IDs using a loose width check. It cannot independently establish the frozen adjacent-gap clustering rule. Preserve the pre-rotation eigenvalues and reconstruct cluster boundaries during verification. |
| **P1** | `control_audit.py:133–141,179–230` discards the repeat spectrum after comparison. Dipole weights also lack independent reconstruction. Cross-solver weight or ratio disagreements can abort the entire audit before recording assessments. Preserve these disagreements as sealed failure flags. |

**Checks passed by source inspection**

- Independent basis enumeration, fermionic signs, Hamiltonian decomposition and symmetry-generator conventions.
- Matching `states.npz` filenames, archive members, SHA-256 bindings and authenticated ciphertext handling.
- Distinct sparse-start seeds and Krylov windows, with separate dense implementations.
- Isolated solver snapshots, single-thread controls and staged review requirements.

**Resource concern.** The largest reference job materializes all eigenvector columns simultaneously through stacked sparse operators. Its 10 GiB allocation lacks a demonstrated peak-memory bound. Chunking these actions would reduce risk.

The audit’s `verified=True` establishes workflow completion even when convergence flags exist. Keep that distinction explicit and prevent outcome-dependent retries.

I relied on dispatcher verification of the branch because Git access was restricted. No files changed, calculations ran, or results were accessed. Actual raw-outcome verification remains pending.

The resource-only cs1 directory remains unused. Revised sources and their checks are frozen before any numerical stage. See plan.md and control_replay.py.
