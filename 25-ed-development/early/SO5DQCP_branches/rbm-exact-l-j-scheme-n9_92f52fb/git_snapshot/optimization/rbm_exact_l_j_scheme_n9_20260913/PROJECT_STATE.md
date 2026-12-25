# Project state: rbm-exact-l-n9-v1

## Completed

- Created branch `codex/rbm-exact-l-j-scheme-n9` without altering the
  repository's pre-existing untracked files.
- Added and locally validated the sparse affine RBM / multistate EC driver.
- Passed 18/18 package-independent RBM core tests.
- Passed the N=5 physical end-to-end smoke test.
- Completed hardened cluster-example N=9 v3 job 2189 with all physics and
  result-integrity gates true; downloaded and reverified all result checksums.
- Added a four-flavour exact-L primitive oracle, N=9 additive and
  discrete-resolved censuses, and an N=4 full-DQCP acceptance oracle.
- Passed 17/17 exact-L/oracle tests independently in the main task.
- Closed the review's affine-cancellation and EC target-boundary findings at
  N=9: the current driver validates both scan endpoints and solves a fifth
  holdout state.  The updated N=5 smoke and v3 N=9 production run both pass.
- Created narrow root commit `efb3b34` on
  `codex/rbm-exact-l-j-scheme-n9`; it contains only this project subtree and
  leaves every unrelated pre-existing untracked file untouched.  The exact v2
  sources executed by job 2188 are archived inside the committed receipts.
- Uploaded the source/config bundle to the independent cluster-example directory
  `dqcp_rbm_ec_n9_20260914_v3`; the archived deployed hashes match the local
  driver, core, configuration, and Slurm control.
- Committed the v3 result, deployment snapshot, receipts, and independent PASS
  review as `639ef41` (`test: certify hardened N9 RBM validation`).

## Evidence

- N=9 ground RBM: rank 3, worst query residual `1.77e-9`, maximum holdout
  energy error within the joint validation table `6.04e-14`, nine-point
  shared-setup-excluded speedup `3.2096x`.
- N=9 multistate EC: rank 18 for four targets, worst query residual `3.34e-9`,
  minimum holdout four-state principal-subspace fidelity
  `0.9999999999999967`, and minimum fourth/fifth-state boundary gap
  `0.546222`.
- N=9 v3 affine validation: independent direct assemblies at both scan
  endpoints and four seeded actions agree to `6.05e-16` relative.
- N=9 exact-L discrete census: 942,277 m-scheme states versus 14,238 L=0
  states in the same vacuum discrete sector, ratio `66.18x`.
- N=4 full-model oracle: authoritative Terms, pair identities, Hermiticity,
  rotation, Cartan conservation, transfer edges, highest-weight and
  independent L2 gates all pass.

## Capability flags

- `rbm_ground_scan_ready = true` for the tested N=9 coupling window and sector.
- `multistate_ec_accuracy_ready = true` for the tested four-state scope.
- `multistate_ec_performance_ready = false` pending a complete matching
  multistate sparse-ED scan.
- `exact_l_oracle_ready = true` at N=4.
- `exact_l_dimension_benefit_ready = true` at N=9.
- `exact_l_production_backend_ready = false`.
- `current_hardened_driver_n9_rerun_complete = true`.

## Unresolved

- Four-tower CFP/reduced-tensor exact-L matvec and compact internal-symmetry
  basis.
- N=6 and N=8 exact-L regression gates.
- Reduced SO(5) Casimir/copy labels and rectangular observables.
- Generalization of RBM/EC beyond one fixed sector, nearby V0 scans, and low
  Ritz states.
- cluster-example accounting storage and GNU `/usr/bin/time` were unavailable;
  peak memory is therefore the retained Julia `Sys.maxrss()` value, 10.385
  GiB, with live `sstat` used during execution.

## Next action

Retain a matching four-state full-ED scan as the next gate before making an EC
performance claim.  For the exact-L route, implement the N=4 four-tower
CFP/reduced-tensor matvec before attempting a production N=9 backend.
