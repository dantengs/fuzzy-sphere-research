# Turn 8: fixed windows and holdout before new-chain sampling

The windows below were proposed after inspecting the existing 48-chain Turn 7
data and exact finite-Theta ED. They are **not blind** on those 48 chains.
For a fresh holdout, the 144-chain analysis trains on IDs 0..95 and validates
on newly generated IDs 96..143; the latter were not used to choose the window.
If fewer chains are complete, no claim of this prescribed holdout is made.

* N=4 V2 raw: tau windows [0.0724,0.2896] and [0.1448,0.3620].
* N=5 (V2,V4) held-out rank-2 GEVP, two declared training choices:
  (t0,td)=(0.0786,0.1572) with fit [0.2358,0.4716];
  (0.1572,0.2358) with fit [0.3144,0.4716] and [0.3144,0.5502].
* Preserve full (V0,V2,V4) and difference GEVP solely as diagnostics.
  Each fit time must have SNR>=2 in the appropriate independent validation
  chain group, every delete-one retraining must succeed with stable rank,
  and all declared dt, Theta, plateau, drift and numerical gates still apply.
* No data-driven window switching is permitted to turn a failed gate into a
  PASS. Multiple windows are sensitivity checks and are not independent.
* Numerical precision remains the pre-existing absolute threshold 1e-10;
  report conditioning, absolute discrepancy and err/kappa separately.
* N=8 exploratory group: 32 planned independent IDs, 0..15 for training and
  16..31 for validation, (t0,td)=(0.16,0.24) and fit window [0.32,0.64].
  These choices were fixed in the run metadata before the corresponding
  measurements; 100 warmup and 45 measurements per chain are a resource-
  limited probe and do not establish thermalization or convergence.
