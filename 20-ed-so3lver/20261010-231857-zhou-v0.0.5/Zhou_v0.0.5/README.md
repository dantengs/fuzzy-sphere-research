# Zhou v0.0.5 — parallel sector workflow and N12 coupling tuning

Submitted on2026-10-06 22:10:14 Asia/Shanghai: **Job3082** (`Zhou005_CPU_Benchmark`) followed by **Job3083** (`Zhou005_N12_GTuning`, `afterok:3082`). The latter independently checks the accepted release and unchanged deployment bundle before starting. Job IDs and the scheduler receipts are in `receipts/submitted.txt`.

Initial queue check:3082 RUNNING on `xeon8488c-1536-0`, with the first actual N8 single-process case passed and parallel cases starting;3083 PENDING on its dependency. This is startup evidence, not an accepted performance result.

Version0.0.5 extends the validated0.0.4 composite-action allocation fix. The physical package remains source tree673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1, CompOperator93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600, and original segment buildera02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6. The rejected tiled-builder candidate is not included.

## Workflow change

The measured N12 continuation spent substantial time in segment assembly at roughly15–18 busy cores, whereas its L1 solve averaged51 cores. This version tests concurrent independent symmetry sectors, rather than assuming a larger thread count makes one kernel faster.

One persistent process owns the (0,0) ground/stress blocks; a second owns the (0,1) current block. Each is bound to one Xeon CPU socket's48 physical cores, with one SMT representative per core. Every process has isolated Julia, BLAS and native-library state. It loads the same hash-bound basis once, retains only its required segment groups, constructs g-independent geometry once, and updates Hden−g*Hpair coefficients at each request. Selected vectors are stored once as raw Float64 with identity/checksum metadata; large operator caches are not written to disk.

The single-process control uses all96 physical cores, buildnative8/BLAS64, and actionground16/current64/stress32. Parallel workers use buildnative8/BLAS24 and actionground16/current32/stress32. This is a process/NUMA/thread-policy bundle comparison, not a claim that one kernel change caused any measured gain. Current-g evaluations, roles, request IDs, session IDs, hashes and source fingerprints are checked to reject stale/mixed replies. Aggregate worker-process RSS is guarded at1350GiB; CPU utilization always uses the96-core allocation denominator.

## Test before release

On the exact production Xeon node, N8 andN10 each run fresh controllers in A1(single),B1(parallel),B2(parallel),A2(single) order. Each evaluates g=.9437,.943651,.9447. The first evaluation includes solver startup/JIT; warm time is the sum of the last two. Comparable total time includes preparation and all three evaluations. Extra continuity/Locked crosschecks are excluded from the timing comparison and reported separately. Cached points are forbidden in timed benchmark results.

Both sizes must pass physics, immutable raw-vector, full returned-energy-window and selected-state-overlap checks. For N10, both forward/reverse pairings must show at least1.05× warm speedup, with no regression in preparation plus all evaluations. N8 throughput is reported but is not extrapolated toN12. A failed test leaves the production dependency blocked; there is no automatic fallback pretending the candidate improved performance.

The accepted release binds worker/coordinator/launcher, complete deployment manifest, physical sources, host, topology and worker settings. N12 has separately pinned source run7dc58101afb93de0a1ccc87d8fc01e6def1c81b4deaf2240c951a7a0a46c6b90 and basis470e0d7418e3238d1fdf23ee01f778a1617bf2890d32f6980e555aa792d1f777; N8/N10 source hashes are not reused as N12 identity.

## New N12 tuning

Only after accepted tests, tune the finite-N root F(g)=2*(ET−E0)/(EJ−E0)−3. Start atg=.9753477137817606, use a safeguarded search within[.90,1.12], at most16 distinct couplings, and require BOTH |F|<=1e-5 and bracket width<=1e-4. The candidate must lie within that bracket and retain>=.95 overlap with the closest distinct g for every anchor.

Ordinary Lanczos is the main solver for these few anchors. The initial point is checked against the original frozen N12 energies; initial/final points also receive repaired LockedLanczos crosschecks, and final ordinary validation uses a separate deterministic seed. Every returned state's original-H residual is checked, plus orthogonality, a closed low-energy window and resolved lower Casimir states. A root of this finite-N gap relation is not proof of a critical CFT or a global ground state across every symmetry sector.

Remote root: `/nfs/work/researcher/Zhou_v005_ParallelTune_20261006`. Both jobs use exclusive `xeon8488c-1536-0`,96 physical cores and1450GiB. The benchmark is capped at8hours, tuning at5days; `afterok` plus the release-profile check gates tuning. Old cancelled Job3067 remains cancelled, and completed fixed-g KK/OPE results are preserved. Submission and validation evidence are in `receipts/`.
