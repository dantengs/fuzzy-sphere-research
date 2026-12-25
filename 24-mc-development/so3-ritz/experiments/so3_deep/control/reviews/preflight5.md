# Review of the restored state residual gate

**One residual-reporting bug remains.**

Archived target residuals are independently recomputed and checked separately from replay. Their flags propagate to `verified_low_modes` through `control_audit.py:97–101,240–242,277`.

However, `control_audit.py:78` still aborts when a declared symmetry residual reaches the threshold, before the crossing flags are recorded at lines 79–86. A reverse crossing therefore remains unreported.

Blind static review only. Dispatcher branch verification relied upon. No tests, writes, or physical data access.

The premature guard on the declared residual was removed, leaving the agreement check and both directions of threshold comparison active. Exceeding the threshold still prevents the affected low-state claim.
