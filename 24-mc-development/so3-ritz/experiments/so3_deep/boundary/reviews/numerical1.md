# Source hold before any numerical submission

**HOLD — two numerical verification gaps remain.**

1. **Parent validation is bypassed.** `border_audit.py:190–192` calls `cap_audit.assess()` directly, skipping `cap_audit.py:35–69,152`. The independent parent dimension count and analytic S/J normalization checks consequently never run. This is particularly important for N > 8, where explicit controls are absent. Restore `validate_row()` before reconstruction.

2. **Missing-root handling is incomplete.** `border_audit.py:81–87,118–132` checks zero padding in C but never requires the corresponding inside and outside moment columns to vanish individually. Opposite spurious directions can satisfy the sum identities. `evaluate.py:98–113` can then retain them and increase rank. Require exact zero rows and columns for every inactive direction.

**Additional integrity limitation.** For N > 8, jointly exchanging the inside and outside blocks on both legs preserves the closure and cross-leg checks. The audit cannot independently authenticate that distinction.

The contact normalization and CAR signs, matrix dimensions, compression orientation, retained-space construction, signed variance, energy shift and common-vacuum ratios are algebraically consistent on inspection. I found no hardcoded spectral targets or result-dependent root selection.

**Scope** — Blind static review only. Dispatcher-confirmed branch used. Independent binary hashing was unavailable because shell approval failed. No execution, physical data access, raw-outcome verification or changes.

## Disposition

Stage zc1 completed only a Slurm resource request test. No job IDs exist and no calculations started. The second protocol will restore all legacy validation calls, enforce each individual inactive column and add an independent all-size check of the upper inside rectangles. No physical comparator or numerical parameter has changed.
