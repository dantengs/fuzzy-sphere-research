PROJECT_STATE_VERSION: rbm-exact-l-n9-certified-v3

COMPLETED:
- Implemented sparse affine FuzzifiED N=9 driver with strict model, filling,
  sector, dimension and configuration-count gates.
- Implemented separate single-state coupling-grid residual-greedy RBM and four-target,
  six-state-snapshot multistate eigenvector continuation.
- Added strict v7 N=9 cache identity, SHA256, basis hash and dynamic
  Hamiltonian replay checks.
- Added affine-action, exact residual, reduced residual, Ritz, orthogonality,
  conditioning, holdout energy/fidelity/subspace and non-finite gates.
- Added repeated method timing, in-process peak RSS, GNU-time control and Slurm
  `sacct MaxRSS` handoff.
- Added machine-readable TOML/CSV/checksum artifacts, unit tests, N=5 physical
  smoke config, N=9 config and reviewed cluster-example control.
- Completed hardened cluster-example N=9 job 2189 and downloaded its
  checksum-verified machine-readable result, exact deployed source, and job
  receipts.

EVIDENCE:
- `test_rbm_core.jl`: 18/18 tests pass on Julia 1.10.12.
- `benchmark_n9.toml --dry-run=true`: schema and N=9 physical contract pass;
  the NFS cache is correctly reported absent on the local Windows host.
- N=5 physical smoke: `physics_pass=true`; affine mismatch
  `2.63e-16`; ground/EC worst query residuals `5.54e-10` and `2.91e-10`;
  maximum holdout energy error `2.84e-14`; minimum state/subspace fidelity
  `0.9999999999999991`; maximum certificate/direct absolute discrepancy
  `1.86e-9`.
- N=9 job 2189: `physics_pass=true`, ground rank 3 and four-target EC rank 18;
  worst query residuals `1.77e-9` and `3.34e-9`; maximum holdout energy error
  `6.04e-14`; minimum holdout principal-subspace fidelity
  `0.9999999999999967`; process peak RSS `10.385 GiB`.
- The two independent endpoint assemblies and four seeded affine actions agree
  to `6.05e-16`; the minimum fourth/fifth exact-state holdout gap is `0.546222`.
- Nine sparse ground-state solves took `35.180 s`.  Ground RBM training plus
  the median nine-point online scan took `10.961 s`, a shared-setup-excluded
  `3.2096x` speedup.  Including the common `288.969 s` sparse setup gives
  `1.0807x` for the first scan; online-only speedup is `1807.0x`.

NEW_CONCLUSIONS:
- The production N=9 cache can remove the tuned-point diagonalization, but it
  cannot by itself certify a coupling interval; residual-greedy off-point
  snapshots and full-ED holdouts remain necessary.
- One mutable union-pattern OpMat is sufficient for both FuzzifiED ARPACK and
  affine residual actions, avoiding full sparse reconstruction at every query.

CHANGED_ASSUMPTIONS:
- The N=9 target is explicitly the production m-scheme/discrete-symmetry block,
  not a dense matrix and not yet an exact L/J-coupled basis transformation.
- Holdouts are deterministic off-grid interior points, rather than random or
  query-grid points, so they cannot become greedy snapshots.

UNRESOLVED:
- A complete matching nine-point four-state sparse-ED scan was not run, so the
  EC path has an accuracy conclusion but no promoted multistate speedup claim.
- The run reused an existing validated tuned-point cache; cache generation is
  not included in its timings.
- GNU `/usr/bin/time` and Slurm accounting storage were unavailable on the
  allocated node.  Final peak memory uses Julia `Sys.maxrss()` and is
  consistent with live `sstat` observations.

NEXT_ACTION:
- Promote the rank-3 ground RBM only for the tested fixed-sector nearby-coupling
  scan; retain residual certification and periodic sparse-ED holdouts.
- Before promoting EC performance, run the full matching multistate baseline.

VALIDATION_RUN:
- Exact commands are recorded in `BENCHMARK_SPEC.md`; local Julia is
  `X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe`
  with `--compiled-modules=no` and the two-depot `JULIA_DEPOT_PATH`.

CONFIDENCE:
- 0.97 for the reported N=9 fixed-sector ground-state accuracy and measured
  timing; lower outside the tested coupling window and scope.

FILES_CHANGED:
- RBMCore.jl
- dqcp_rbm_ec_benchmark.jl
- benchmark_n9.toml
- benchmark_smoke_n5.toml
- test_rbm_core.jl
- clusterseu_n9.slurm.sh
- BENCHMARK_SPEC.md
- README.md
- STATUS_DELTA.md
- results/smoke_n5/* (local smoke evidence)
- results/n9_certified/* (cluster-example job 2188 scientific evidence)
- results/n9_cluster_receipts/* (deployment/job receipts)
- results/n9_certified_v3/* (promoted cluster-example job 2189 evidence)
- results/n9_cluster_receipts_v3/* (v3 deployment/job receipts)

## Exact-L direct integration delta (2026-09-14)

COMPLETED:
- Added a direct FourTower-to-RBMCore adapter for N=6 dense-reference,
  N=8 packed matrix-free, and N=9 lazy matrix-free component actions without
  changing `exact_l_backend/FourTowerDQCP.jl`.
- Added deterministic four-state snapshot/query regression, strict energy,
  normalized-residual, Ritz, orthogonality, conditioning, non-finite, and
  degenerate-subspace gates.
- Added split wall/thread/memory accounting, machine-readable TOML/CSV
  artifacts, a lazy-interface unit test, and a reviewed unsubmitted N=8 Slurm
  control.

EVIDENCE:
- Adapter tests: 13/13 pass.
- N=6: `physics_pass=true`, dim 556, rank 12, action error `5.15e-16`,
  maximum energy error `1.95e-14`, worst EC direct residual `1.30e-9`, and
  minimum degenerate-pair fidelity `1.0`.
- N=8: `physics_pass=true`, dim 26,452, rank 12, action error `2.43e-15`,
  maximum energy error `5.86e-14`, worst EC direct residual `1.76e-9`, and
  minimum degenerate-pair fidelity `1.0`.
- Final one-thread runner walls were 14.779 s (N=6) and 143.329 s (N=8);
  peak RSS was 0.659 GiB and 2.862 GiB, respectively.
- N=9 compact C+, W+++: `physics_pass=true`, dimension 14,238, ground RBM
  rank 4 and EC rank 16,
  action error `2.18e-16`, maximum energy error `5.68e-14`, worst direct EC
  residual `5.43e-13`, and upper-pair subspace fidelity
  `0.9999999999999976`.
- Ground RBM energy error/direct residual/fidelity are `7.46e-14`, `1.62e-13`,
  and `0.9999999999999967`; the exact fifth-state boundary is `0.197244391`.
- The exact-L query's five energies independently match the older FuzzifiED
  full-spectrum inventory to `4.48e-13` maximum absolute difference; selected
  level keys/CSV lines and the inventory SHA256 are retained in a companion
  TOML without modifying the original run summary.
- N=9 final runner wall/process CPU were `450.386/443.141 s`; peak RSS was
  `3.267 GiB`.  The retained endpoint-only negative control has rank 8 and
  fails only the unchanged residual gate (`7.999e-7`).

NEW_CONCLUSIONS:
- A rank-12 EC space from three nearby exact-L snapshots certifies both N=6
  and the N=8 multiplicity-stress backend at two off-snapshot couplings.
- One N=8 packed sector is sufficient for the entire regression; rebuilding
  a packed Hamiltonian per coupling is unnecessary.
- The production-matching N=9 C+, W+++ vector dimension is reduced from
  942,277 to 14,238.  Four symmetric off-query snapshots are required here:
  the two endpoints alone give accurate energies but fail residual certification.

CHANGED_ASSUMPTIONS:
- FourTower now exposes both grouped block-lazy action and a compact C/D8
  orbit isometry.  The production-shaped N=9 adapter uses 14,238-dimensional
  C+, W+++ `CompactOperator`s; the 213,944-dimensional charge-only BlockLazy
  and older edge-wise lazy actions remain backend/diagnostic routes.

UNRESOLVED:
- Snapshot vectors were not persisted, so the negative-control, EC-only, and
  final dual runs cost `1175.204 s` actual wall in total.  Future runs should
  persist them; the derived cached production increment is `176.269 s` with
  an exact validation query or `121.706 s` without it.
- Local N=6/N=8 and cluster-example N=9 job 2189 differ in N, representation,
  hardware, core count, query count, and cache use; thread-hour products are
  reported only as resource-accounting context, not linear scaling.

NEXT_ACTION:
- Persist future compact snapshot vectors so adding inner snapshots costs only
  the measured production increment; retain periodic exact holdouts.
- Review (but do not submit here) `clusterseu_exact_l_n8.slurm.sh` if a
  like-for-like cluster-example N=8 receipt is still desired.

VALIDATION_RUN:
- Exact commands and the non-PATH Julia 1.10.12 path are recorded in
  `BENCHMARK_SPEC.md`; final artifacts are under `results/exact_l_n6` and
  `results/exact_l_n8`.
- `MANIFEST.toml` plus verified `SHA256SUMS` companions now bind results and
  the applicable runner, adapters, RBM core, and backend inputs for N=6, N=8,
  and all three N=9 compact attempts; the final companion also binds the
  independent inventory.
- `provenance_note.toml` transparently corrects the final summary's
  documentary `CD8_STATUS.md` checksum transcription without changing any
  original numerical output; no calculation or gate consumed that literal.

CONFIDENCE:
- 0.98 for N=6/N=8 integration and the N=9 same-sector four-state result
  within the tested coupling window; lower beyond four states or this sector.

FILES_CHANGED:
- FourTowerRBMAdapter.jl
- FourTowerCompactRBMAdapter.jl
- exact_l_rbm_ec_regression.jl
- exact_l_n9_minimal_ec.jl
- test_four_tower_adapter.jl
- clusterseu_exact_l_n8.slurm.sh
- EXACT_L_RBM_EC_RESULTS.md
- BENCHMARK_SPEC.md
- README.md
- STATUS_DELTA.md
- results/exact_l_n6/*
- results/exact_l_n8/*
- results/exact_l_n9_minimal_ec/* (negative control)
- results/exact_l_n9_compact_ec/* (certified result)
- results/exact_l_n9_compact_rbm_ec/* (final dual/fifth-boundary result)

## Julia-8 outer eigensolve delta (2026-09-14)

COMPLETED:
- Added selectable `serial`/`threads` solve modes to the N=9 compact runner.
- Threaded mode launches the four snapshot solves and independent query solve
  together, retains deterministic result order, and leaves each BlockLazy
  action internally serial.
- Added v5 solve-concurrency/process-CPU/RSS instrumentation, an N=6
  matrix-free equivalence harness, and an isolated Julia-8 Slurm control under
  namespace `dqcp_exactl_rbm_ec_n9_20260914_threads8_v1`.
- Independent review repeated the 34/34 gate twice, closed the affinity issue
  with `JULIA_EXCLUSIVE=0`, and passed the implementation for deployment.
- Remote syntax/runtime/hash preflights passed and the control was submitted
  exactly once as Slurm job 2269.  It later completed PASS with empty stderr
  and verified result/control hashes.

EVIDENCE:
- `test_exact_l_outer_threads.jl`: 34/34 pass with Julia/BLAS `8/1`.
- All five threaded N=6 jobs used distinct start threads `[2,3,6,7,4]`.
- Serial/threaded exact energies were bitwise identical; maximum threaded
  normalized residual was `2.75e-11`, and minimum subspace fidelity was
  `0.9999999999999956`.
- Warm small-N concurrent phase wall was `0.1370 s`, summed solve walls were
  `0.4086 s`, and measured phase process-CPU/wall was `2.280`; these validate
  outer concurrency and telemetry, not N=9 speedup.

NEW_CONCLUSIONS:
- The shared exact-L operator contract is race-free for concurrent read-only
  solves when each Lanczos solve owns its basis/workspace and nested BLAS is
  disabled.

CHANGED_ASSUMPTIONS:
- The repeat no longer allocates eight idle cores: Julia uses eight threads,
  with at most five concurrent outer solve tasks.  Inner BlockLazy action
  threading remains explicitly out of scope.

UNRESOLVED:
- The single-pair job-2257/job-2269 result is not a statistical scaling study;
  its final runner walls are 639.919/358.481 s and peaks are 3.272/7.150 GiB.

NEXT_ACTION:
- Use matched requested CPUs and bounded c1/c2/c4/c5 concurrency; preserve
  definition-aligned time/memory receipts and repeat each configuration.

VALIDATION_RUN:
- Exact local command and metrics are recorded in `THREADS8_PREFLIGHT.md` and
  `BENCHMARK_SPEC.md`. No local N=9 run was made; the remote production job is
  job 2269.

CONFIDENCE:
- 0.98 for correctness/determinism and the completed isolated N=9 result;
  statistical performance conclusions require the repeated scaling campaign.

FILES_CHANGED:
- exact_l_n9_minimal_ec.jl
- test_exact_l_outer_threads.jl
- clusterseu_exact_l_n9_threads8.slurm.sh
- THREADS8_PREFLIGHT.md
- BENCHMARK_SPEC.md
- README.md
- STATUS_DELTA.md
