# Independent review: v0.0.5 persistent role workers

Scope: compare the unchanged optimized physical package in one persistent process using 96 physical cores against two isolated persistent role processes, each using one 48-core Xeon socket. Role00 owns ground/stress and shares its pair geometry; role01 owns current. The new authorized N12 tuning job is separate from the cancelled Job3067. This reviewer performs no submission or live-job mutation.

## Scientific invariants

Package tree must remain `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1`, CompOperator `93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600`, and original segment builder `a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`. This is a workflow/placement change, not another physical-kernel patch.

Both modes must use identical saved basis bytes, physical model/helpers, g, deterministic full-block initial-vector seeds, solver parameters, original-H residual/orthogonality/C2/window gates and anchor ranking. Each point needs all three roles at the same exact g before the signed function is assembled:

`F(g) = 2*(ET−E0)/(EJ−E0)−3`.

The current gap must be positive. N12 reference at g=0.9753477137817606 is E0=15.356198897678741, EJ=18.416864416605975, ET=19.958677688921846, F=+0.0075019715687703. Initial frozen-anchor agreement is mandatory. A pure-C2 warm start is not a substitute for the full-block lowest-state search.

Closed common spectral windows and unresolved lower C2 states must be treated consistently across process modes. Degenerate eigenvector gauges must not be compared by signed columns. Initial/final ordinary-solver comparisons, where enabled, must use the same selected physical point and record their actual solver/source identities. Final nearest-distinct-g continuity cannot be satisfied with an ordinary/Locked duplicate at the same coupling.

## Protocol and isolation contract

Every request/reply must bind a fresh session nonce, request ID, worker role, exact g, solver action and immutable package/model/basis identity. Metadata must describe the worker's actual loaded state rather than merely echo arbitrary fields from the request. Reject stale, duplicate, mixed-g, wrong-role and wrong-session responses. Use atomic publication, detect worker death/timeouts, and allow only one active point per worker unless an explicit separate state machine proves safety. New sessions must not consume abandoned requests or replies from old workers.

Set H coefficients to the request's g before solving every assigned target. Geometry and segment operators may be retained because their definition is g-independent; previous eigenvalue results may only be reused with their exact point/source identity. Process isolation prevents shared mutable BLAS settings or coefficient arrays between role workers, but does not by itself validate protocol freshness.

## Resource and performance contract

The comparison changes concurrency, affinity, NUMA placement and thread policy together. Report bundle-level cold initialization and warmed multi-g throughput separately; do not attribute a gain to a single kernel or claim a universal NUMA effect from one run. The three fixed benchmark couplings must be identical and ordered consistently in both modes. A/B order balance and equivalent correctness gates remain necessary.

CPU utilization always uses the total 96-physical-core allocation denominator. Summed worker CPU time divided by coordinated wall time is a useful process-level metric; per-worker utilization has a separate 48-core denominator and must be labeled distinctly. Do not add inclusive parent/child timer scopes as disjoint costs. Prior observations of scalar H construction at about 15 busy cores and action near 51 busy cores motivate measurement, not a promise of full occupancy.

The 1350 GiB guard must monitor the aggregate RSS of both worker process trees, not just the coordinator or one Julia PID. Avoid double counting a PID while traversing descendants. Summed RSS may count shared pages more than once; label it conservative aggregate RSS, not unique physical memory. Preserve the guard during concurrent construction, point solves and validation, and terminate the complete experiment on a worker failure or memory-limit event.

Affinity must select one logical representative per physical core. Baseline uses both 48-core sockets; each parallel role uses a disjoint full socket. Record the actual selected CPU/core/socket map. Worker/native/BLAS thread counts must be compatible with the role's allocated CPU set.

## N12 tuning acceptance

Search only [0.90,1.12], at most 16 distinct g values. Success requires |F|≤1e-5 and a verified bracket width≤1e-4, with the selected point inside that final bracket. Handle exact-zero endpoints; otherwise retain an opposite-sign bracket. Count unique couplings rather than protocol retries or same-g ordinary checks. If no bracket, a numerical/identity gate failure, or the budget limit occurs, preserve evidence and report a nonaccepted result.

Final overlap with the closest distinct evaluated g must be at least 0.95 for each anchor. A finite-N stress/current-gap match is not proof of a critical CFT, conformal-primary identity or global ground state in all sectors. N12 execution must be released only after the actual N8/N10 single/parallel gates pass.

## Review status

**PASS for submission of the real N8/N10 benchmark and the conditionally released N12 scan.** N12 must remain blocked unless the real benchmark release gate passes. This is not acceptance of a v0.0.5 speedup or an N12 tuned result.

Final reviewed sources:

| File | SHA256 |
|---|---|
| `code/coordinator.py` | `92e11ef4e41167ddd28b3f7bef2a826287979b9684706887416be41c918cd95f` |
| `code/launch_worker.py` | `6205c5d27b11c492daef315a367094c55537adc253c7964e6390a6fbdb3423d8` |
| `code/sector_worker.jl` | `f282f8911f304682cf3bf84d48dc101bcb8c7d34556b19a211936caf2c2df3a8` |
| `code/release_gate.py` | `85ddecda1fefc54b824049b219b27165ba08ed8450cc4faeafee468baf516ee7` |

### Issues resolved before acceptance

- Large basis hashing uses 8 MiB streaming blocks instead of loading the ~49 GB N12 segment payload into Python memory. Production checks separately pin the N12 basis and source-run identities.
- Coordinator and worker agree on the full KrylovKit-tree versus repaired Locked-file hash fields. Requests/replies bind session, request hash, role, g, solver/revision and source/worker fingerprints. Compare responses also validate both solver/revision identifiers.
- Worker geometry is retained, but coefficients are set to the requested g before each solve. Source loading retains only the segment groups required by that role after validating the common complete basis. Cached states have exact point/source/config identities and hash-bound raw vectors.
- Benchmark points explicitly reject cache hits. There is no unmeasured warmup solve: the first of three measured points includes solver JIT where applicable; the warm metric is the sum of the remaining two points. Comparable total is preparation plus all three evaluations, excluding the separately labeled cross-solver/continuity validation.
- Aggregate RSS traversal covers both worker process trees, scans all task child lists and deduplicates process IDs. Worker death, timeout, guard triggers and unclean forced shutdown fail the workflow while preserving numerical caches.
- Protected input/output paths are separated. Released production worker configurations must exactly match the measured role/thread/solver policy. The full deployment-manifest digest binds physical helpers, environments and deployment scripts in addition to the three program-source hashes; the tuning launcher verifies the unchanged bundle before starting.

### Actual local numerical and protocol evidence

The final coordinator's actual N6 single/parallel tests are in `code/coord_tests_final_n6_single` and `code/coord_tests_final_n6_parallel`, with their comparison in `code/coord_tests_final_n6_comparison.json`. They use the final three source hashes above. An independent reviewer replay rehashed all selected raw vectors, checked their norms and diagnostic arrays, recomputed F, validated lowest-C2/interior-window conditions, and compared all nine selected vectors across the three g values:

- Maximum energy difference: 0 at saved precision.
- Maximum normalized overlap error: `2.22e-16` (the stored unnormalized-dot comparison differs from one by at most about `2.4e-15`).
- Maximum recorded all-state H residual: `5.10793114981768e-10`.
- Maximum recorded C2 residual through the selected anchors: `6.91814975927158e-14`.
- Both worker sets exited cleanly with code zero; timed evaluations were uncached.

These are Windows local functional/physics tests with unpinned local cores, not production timing evidence. Worker regressions additionally exercise ordinary/Locked comparisons, a fresh ordinary revision, nearest-g overlaps, restart cache hash preservation and stale/out-of-range request rejection. Coordinator regressions cover root bounds/zero endpoints/budget, topology partitions, release rejection, stale messages and lifecycle failures.

### Independent release-gate fixture tests

`reviewer_release_tests.py` invokes the unmodified release CLI against explicitly synthetic tiny benchmark receipts/vectors in disposable workspace directories. It uses the actual pinned 635-byte N12 run header only to exercise that digest gate. It performs no Julia solve and generates no retained production release profile.

All **22 cases pass** on the final release-gate SHA above, verified unchanged throughout the test. Valid short-host and actual FQDN cases are accepted; numerically valid but slow N8 data remain eligible because N8 performance is informative only. Corrupted source/code/cache/vector hash/norm/origin, bad H diagnostics/window/rank, hostname/core layout, N12 source run, worker exit, missing Locked comparison, negative timings/gaps and out-of-range g are rejected. Both N10 warm-performance and total-regression failures preserve `benchmark_verification.json` but do not produce an accepted release. The retained `receipts/reviewer_release_tests.json` is explicitly synthetic-only; all temporary profiles were deleted.

### Production release and interpretation

The real release requires N8 and N10 numerical checks, raw selected-vector origins/hashes/norms and cross-configuration overlaps, full common low-energy spectra, identical source/g/seed/solver policy, uncached evaluations, successful worker exits and the same approved Xeon host/96-core layout. The actual host may use either the known short name or `example-node-1536-0.cluster.home.arpa`; every run in a benchmark must use the same exact name, and the accepted profile preserves that name for the scan.

For N10, **both ABBA pair directions** must show at least 1.05× warm throughput and no regression in preparation plus all three evaluations. Failure does not silently fall back to an unvalidated production mode. N8 need not show a speedup. Selected-vector tests do not claim a full eigenvector-subspace comparison where higher returned vectors were not exported; full-window energies and recorded residual arrays remain checked.

The final N12 implementation is stronger than the optional cross-solver minimum: it performs initial and final ordinary/Locked checks, a fresh ordinary final solve, mandatory frozen initial energies and nearest-distinct-g continuity. Its final reported F is taken from the independent final solve, with the search value retained separately.

One nonblocking telemetry qualification: the outer `prepare_all_selected_roles` phase records entry thread labels before `prepare` changes to the selected builder policy. Its wall/CPU/RSS measurement is valid; use the nested preparation timers and `ready.configuration` for actual build-thread counts rather than reading the outer entry labels as the active policy.

No Slurm job was submitted or modified by this reviewer. No exact-CFT, maximal-occupancy, N12 scaling or production-speedup conclusion follows from the local/fixture tests; those remain contingent on the actual gated runs.
