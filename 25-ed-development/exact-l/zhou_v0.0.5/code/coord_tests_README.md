# Coordinator contract and local verification

Final tested coordinator SHA-256: `92e11ef4e41167ddd28b3f7bef2a826287979b9684706887416be41c918cd95f`.
Launcher: `6205c5d27b11c492daef315a367094c55537adc253c7964e6390a6fbdb3423d8`.
Worker: `f282f8911f304682cf3bf84d48dc101bcb8c7d34556b19a211936caf2c2df3a8`.

The local N6 checks are functional/physics checks, not performance release evidence. The final single and parallel controllers were run concurrently on unpinned Windows cores to exercise isolation, using local-only `--compiled-modules=no`; they must never be used to claim a speedup. Both completed three ordinary-solver points, continuity comparisons, an independent Locked comparison and clean worker shutdown. All timed point targets reported `cache_hit=false`. Nine cross-configuration selected-vector comparisons had exactly equal returned energies and absolute overlap differences below 2.5e-15. See `coord_tests_final_n6_comparison.json` and the two `coord_tests_final_n6_*/summary.json` receipts.

`coord_tests.py` passes eleven test methods with additional subcases: two-sided root search and boundary roots; exact initial roots; narrow bracketing of small initial residuals; strict point budgets and unbracketed/nonfinite failure; topology; release rejection and separate N12 basis/run identity; wrong session/request hash/role/source/id; aggregate RSS/timeout/process-exit guards; protected input paths; all-state H/anchor diagnostic gates; and rejection of cached benchmarks.

## CLI

Python 3.11 or newer is required for stdlib `tomllib`.

```text
python coordinator.py benchmark --N 8 --mode single \
  --source-root INPUT --output FRESH_OUTPUT --physics-dir PHYSICS \
  --julia JULIA --project JULIA_PROJECT --cross-locked

python coordinator.py benchmark --N 10 --mode parallel \
  --source-root INPUT --output FRESH_OUTPUT --physics-dir PHYSICS \
  --julia JULIA --project JULIA_PROJECT --cross-locked

python coordinator.py scan --N 12 --release-profile release_profile.json \
  --source-root PROTECTED_N12_INPUT --output SCAN_OUTPUT --physics-dir PHYSICS \
  --julia JULIA --project JULIA_PROJECT
```

Production mode requires an actual Linux allocation containing exactly 96 physical cores on two 48-core sockets. It selects one logical CPU per physical core. Single mode uses one all-role process on all 96 cores; parallel mode uses separate 00 and 01 processes, each confined to one socket. A local-only `--local-test-cores 4` override is allowed for N<=8 and is explicitly marked as ineligible for production release.

Default benchmark g values are `.9437,.943651,.9447`. Exactly three distinct bounded values are required. A benchmark output with an existing cache is rejected; every timed target must also explicitly report no cache hit. `warm_evaluate_wall_seconds` sums the second and third end-to-end evaluate calls. `comparable_prepare_plus_evaluations_seconds` adds worker preparation and all three evaluations. The first evaluation may include solver compilation. Comparisons and cross-solver validation are outside these performance sums and remain visible in RPC timings and full controller resource totals.

## RPC and recovery

Each controller invocation creates a fresh `rpc/<controller-session>/<role>` folder and passes the persistent `cache/<role>` root via `ZHOU_POINT_CACHE_ROOT`. The worker generates its own `session_id` in `ready.toml`. Every request binds that session, a unique request ID, role, N, command, g values, solver and revision. Replies must match the actual request bytes' SHA-256 plus source and worker fingerprints. Full eigenvector/operator arrays do not cross the RPC channel; selected vectors remain in worker checkpoint files.

Ordinary solves are the scan's main path. Initial/final repaired Locked solves and an independently seeded final ordinary revision are checks. A failure, timeout, memory guard or signal terminates worker process groups and preserves completed checkpoints. Clean shutdown timeout/nonzero worker exit fails the workflow rather than publishing success. Protected input roots cannot be output destinations. Basis SHA is streamed in 8 MiB chunks and computed only once by the controller.

Linux telemetry sums worker process-tree RSS, including children spawned by any worker thread, without counting process IDs twice; shared pages can still be counted multiple times. The 1350 GiB guard is deliberately an aggregate-RSS bound, not a unique physical-memory measurement. CPU totals and average occupancy use the fixed 96-core production allocation, with per-worker CPU/affinity records. Windows local tests use main-process working-set sampling and explicitly lack descendant coverage.

## Release and root gates

The independently produced release profile must accept the exact coordinator/launcher/worker code, package/repair hashes, fixed topology, selected worker configurations and separately approved N12 run/basis hashes. It may pin the benchmark hostname. N8 numerical acceptance is required; a N8 speedup is not required. Parallel release requires both N10 paired warm speedups to be at least 1.05 and both comparable-workflow nonregression flags to be true. Failed performance does not silently enable N12 parallel tuning.

The scan stays in `[.90,1.12]`, uses at most sixteen distinct couplings, and requires both `abs(F)<=1e-5` and bracket width `<=1e-4` for `F=2(ET-E0)/(EJ-E0)-3`. The chosen point must lie in the final bracket. The closest distinct evaluated coupling must have all three anchor overlaps at least .95. The final ordinary and Locked checks must agree in energy and overlap. The returned claim is finite-N gap matching, never a CFT critical point.

The initial Windows test without `--compiled-modules=no` hit a Julia precompilation pipe error and correctly failed/cleaned up; its failure receipt is retained separately. The final functional receipts use the tested local-only flag. No cluster job was submitted by this coordinator implementation workstream.
