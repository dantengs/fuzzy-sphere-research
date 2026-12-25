# Review after synthetic serialization failure

**Hold rerun for one Windows compatibility fix.**

- `joint.py:90,176–177` correctly addresses the recorded JSON serialization failure.
- `synthetic.py:119` retains the problematic conversion before `eigvalsh`. Replace it with `m["scalar"].astype(np.float64)` to avoid another dtype failure.
- `check_joint.py:83,95` permits `3e-7` energy discrepancies and subsequently uses archived values. This leaves a coordinated-tampering gap. Tighten synthetic replay tolerances.

No deliberate cheating or physical-data access found. The failure receipt matches the supplied traceback. Static review only. No tests, calculations or writes performed. Branch verification relied on the dispatcher.

Applied the same explicit Windows dtype conversion to the synthetic eigensolve and reduced the absolute independent replay limit in all synthetic tests to 1e−13. The numerical path retains its separately declared bound and will have a second spectral audit.
