# Task C state delta: DQCP K projection

**PROJECT_STATE_VERSION:** `so5-dqcp-k-v5-full-queue-20260902`

**COMPLETED:**

- Independently verified that state v4 was generated on the four-flavour,
  half-filled SO(5) DQCP branch.
- Reproduced the N=4 rank-deficient rejection and N=6 full-rank acceptance.
- Derived and implemented the Wigner--Eckart reconstruction needed to extend
  the scalar K2 method to spins 1--3.
- Evaluated all 171 registered retest levels in 105 exact-symmetry channels at
  N=6,7,8.
- Ran 48/72-state cutoff and 0.10/0.25/0.50 threshold sensitivity.

**EVIDENCE:**

- N=4 rank 1/2; raw generator retained.
- N=6 rank 2/2, condition `7.847e3`, vacuum leakage improved by 3.47x,
  phi/T held-out fidelities above 0.999.
- All 105 queue channels reachable and cutoff closed; minimum closure margin
  `1.08816`.
- Maximum H/L2/C2 residuals `9.16e-10 / 5.23e-8 / 6.19e-9`;
  K2 Hermiticity error zero.
- 169/171 per-level classifications are stable under 48 -> 72 states.
- Tests: 17 baseline boundary/CLI/quantum-number, 7 Wigner--Eckart/queue CLI,
  23 projected-OPE regression, and 1 queue-plan coverage test passed.

**NEW_CONCLUSIONS:**

- The current singlet l=1 generator can reach every representation/spin/parity
  channel in the present zero-weight queue; no channel requires an energy-only
  fallback.
- Final evidence split: 49 primary-subspace supported, 104
  descendant-dominated, 16 mixed/threshold-indeterminate, 2 cutoff-sensitive.
- State-v4 numerical data are valid, but “primary” should be qualified as a
  finite-size DQCP K-primary candidate/subspace.

**CHANGED_ASSUMPTIONS:**

- The scalar identity `K2=3 Kz^dagger Kz` is not applied to non-scalars.
  Spin `ell>0` now sums `ell'=ell+/-1` with Wigner--Eckart weights.
- Classification confidence now requires cutoff stability in addition to a
  low-K2 threshold.

**UNRESOLVED:**

- Two medium-priority unclassified rows are cutoff sensitive:
  `n6_level_0111`, `n7_level_0091`.
- Finite N and the two-candidate microscopic ansatz prevent exact-CFT primary
  claims.
- The `partial S` calibration anchor remains a nearest-dimension finite-size
  identification.

**NEXT_ACTION:**

- Use the classified queue to target projected OPE calculations only for
  stable, high-priority low-K2 subspaces; keep mixed/sensitive rows unresolved.
- If coefficients are refined, add a new DQCP microscopic candidate and repeat
  the same rank/condition/holdout/cutoff gates.  Do not import O(5)-vector
  coefficients.

**VALIDATION_RUN:**

- Canonical queue eigenspaces: 72 states/sector at N=6,7,8.
- Sensitivity eigenspaces: 48 states/sector at N=6,7,8.
- Thresholds: K2 `0.10, 0.25, 0.50`.

**CONFIDENCE:** `high` for the model boundary, derivation, and generated
finite-size matrices; `medium` for stable evidence classifications; `low` for
exact-CFT interpretation.

**FILES_CHANGED:** only new files and outputs under
`dqcp_reproduction/dqcp_k_projection`; no shared general docs overwritten and
no Git commit made.
