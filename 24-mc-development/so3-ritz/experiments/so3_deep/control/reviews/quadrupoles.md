# Independent review of the full and pairing quadrupoles, supervision and manufactured plots

## Blind review verdict

**cs8 — not cleared as originally inspected.** Its trial connected-weight cutoff was scale-dependent, while the independent audit used an absolute cutoff.

**cs9 — the current source addresses that discrepancy and the requested quadrupole and drift corrections.** The worktree advanced during review. I rechecked the current files for consistency and stability.

### Physics and implementation

| Check | Finding |
|---|---|
| Filled-shell seed | Correct up to sign. The density quadrupole annihilates the projected filled shell, giving \(Q_H A=-Q_{\rm pair}A\). |
| Improved vacuum | Correct. Five positive channels and the independent six-density-minus-pair construction implement the same PH-even energy quadrupole. Both improved vacua receive direct vector comparisons. |
| Connected weights | Current source consistently uses the strict absolute \(10^{-12}\) cutoff. T and Tpair remain separate, with matching missing-weight and comparison rules. |
| Final drift | Correct. `assess.py:50–62` requires increasing actual depth and symmetry rank. `control_audit.py:277–290` independently reconstructs the first occurrence of each rank. Repeated depths cannot establish drift convergence. The frozen closure alternative remains intact. |
| Dipole | The independent action, first eligible cluster, coverage, leakage and weight conditions agree. Additional audit failures suppress the diagnostic. |
| Data interfaces | Four primary jobs, thirteen audit checks, 64 trial NPZ members and two reference NPZ members are coherent. State arrays use float64 and determinant words use int64. |
| Isolation | Separate producer snapshots, sealed inputs, private output capture and independent post-processing are consistent. I found no result-feedback path in the reviewed numerical source. |

### Integrity findings

- `repeat_control.py` correctly compares the original and corrected vector archive hashes and reconstructs the unchanged JSON by removing new diagnostics and restoring Tpair under the original T key. This checks unchanged outputs byte-for-byte.
- **Publication binding remains incomplete.** `publish_control.py:282–285` checks the repeat summary’s internal equality without independently matching its current hashes and manifests against the active proof. The live repeat verifier performs stronger checks.
- The replay checks numerical array content, but certificate and basis dtypes are not all explicitly enforced.

### Third manufactured suite

Both receipts and all six named artifacts passed independent byte-level SHA-256 verification. PNG checksums, PDF cross-references and point-series structure also passed.

| Suite | Recorded rejected alterations | Receipt SHA-256 prefix |
|---|---:|---|
| Block | 27 | `02cfe83e5d856195` |
| Control | 13 | `0396a5ea2513e526` |

Three publication source hashes matched. **`publish_control.py` differs from both receipts**, with recorded prefix `810240ada963` and current prefix `9f43922472d3`. The manufactured evidence therefore establishes coverage of the recorded version only.

The tower lower-bound derivation and manufactured assertions are mathematically consistent. I reviewed their source without rerunning them.

**Scope:** Git access was restricted, so I relied on dispatcher branch verification. No scientific code was executed, no files were changed, and no physical data were accessed. Actual raw scientific outcomes remain independently unverified in this review.

The release guard now checks both recorded manifests, the job labels, receipts, latest authenticated result digests and unchanged earlier fields. The third synthetic receipt is attached to its exact Git snapshot. Changes after it include the separate one-step descendant check.
