# Independent review: fresh N12 KK/OPE at the accepted coupling

2026-10-08. This review covers the new seven integer blocks, two half-sector blocks, source-window selection, KK/OPE replay and monitoring contracts. Only g-independent old bases may be reused. All new-g eigenvectors, generator calibration, normalization and OPE values must be newly computed. The reviewer performs no job submission or live-job mutation.

## Accepted point

The supplied `receipts/selected_g.json` has SHA256 `f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390`. Independent arithmetic replay gives:

- g=1.0092383457693275.
- E0=14.249922893434372, EJ=17.393037594566422, ET=18.964588654095728.
- F=2(ET−E0)/(EJ−E0)−3=−4.0030589514294945e−6.
- Final bracket [1.0091893457693275,1.0092383457693275], width 4.9e−5; nine distinct evaluated couplings.
- Nearest-distinct-g overlap is at least 0.9999999998827; the recorded ordinary/Locked anchor-energy discrepancies are at most 1.43e−13.

This is an accepted finite-N current/stress-gap matching point, not an exact critical CFT. Phi, the first nonvacuum scalar and internal T14 must be identified dynamically from fresh integer spectra; their independent same-g tuning diagnostics may cross-check energies, but may not supply old eigenvectors or OPE normalization.

## Source and basis identities

The loaded implementation is package `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1`, CompOperator `93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600`, unchanged segment builder `a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`, and unchanged half model `4c5c9e9d7ba52b774da530d58cea3ce2ee15fb13a47e3d57faa7d8eb656f1cf8`.

The new run metadata must identify these actual sources and the accepted g. Old integer/half segment payloads retain their original producer metadata and bytes, with an explicit `basis_origin` proof in the new run metadata and import receipts. A new run envelope plus an unchanged hardlinked basis is acceptable; relabeling the old basis or any old eigensystem as a new producer is not. No legacy L0/L1 eigenstate import is permitted, including the previously completed half L0.

## Spectrum and window contract

Integer coverage is (0,0), L0–L3 and (0,1), L0–L2. Half coverage is (1/2,1/2), L0/L1. This does not enumerate every SO(5)/angular block or the whole Hilbert space.

The two integer producer processes may have different execution/affinity receipts but must have identical actual run metadata before their payloads are combined by hardlinks. The requested k24 producer metadata is never rewritten to k10. A source view consists of the first ten states extended through its terminal energy cluster, with full original indices, full producer payload SHA, selected count and closure gap/tolerance recorded. Source counts are dynamic, not hardcoded to 40 or 41.

Real payload SHA and derived view identity must be separate. The same k24 payload underlies both a selected prefix and a full target window; they are different matrix windows even though the file SHA matches. Use `view_id=hash(payload_SHA,selected_indices)` for view equivalence, same-window Hermiticity, cache/calibration/current-KK bindings and projected-Q row mapping. Do not call this derived hash a file checksum. Reverse reduced-element checks must align common original indices when the underlying payloads match; different k40 target payloads may have independent phases/rotations and cannot be aligned by ordinal alone.

If valid k24 sources exist, target-only k40 extension should preserve their source views. If a k24 producer fails before saving a usable checkpoint, the fallback must either identify a genuine k40 source producer or fail closed; it cannot pretend missing k24 data exist. This needs an explicit orchestration path, not just a comment recommending k40.

All returned vectors need finite/sorted values, requested-count, orthogonality, absolute H/C2 residual and window checks. A target's contiguous-lowest-energy global frontier may certify an empty same-C2 lowering contribution as zero; an absent angular block or insufficient energy frontier may not. Keep same-L angular contributions and weights (L0:3; L1:1/3,1,5/3; L2:3/5,1,7/5), strict residual-aware lowering and actual projected-H mixing diagnostics.

## New OPE and postprocessing

Refit the generator at the new g; preserve the corrected pairing m reversal, phase and rank factors. The existing generator module must remain unchanged. Distinguish enforced calibration constraints from independent derivative-gap diagnostics.

Compute a fresh raw Gamma2 vacuum-to-phi denominator at R²=N. Raw and KK-projected estimates need explicitly recorded coefficient matrices and separate normalization/basis labels. The half current uses sqrt(3)|M1|/|M0phi|; its independent internal-T14 component uses sqrt(2)|M0|/|M0phi| and must agree with the fresh raw integer T14 component normalized by sqrt(5)/2. Signed rank-one reversal includes the minus sign; no old 0.9753477 normalization or old hardcoded phi/T14 energies may enter these new measurements.

Actual N4/N6 end-to-end tests at g=0.95 are required to exercise this new-g path. Old-g constants may remain only in explicit basis-origin descriptions or separate old-point reference branches, not the tested .95/production computations. Finite-N K² candidates and OPE estimates are not upgraded to exact CFT statements.

## Monitoring interpretation

Slurm task sampling and raw `sstat` output must be retained with timestamps. `AveCPU` is a Slurm CPU-time field, not itself a utilization percentage. When accounting storage is unavailable, final process-tree CPU/wait4 statistics must be labeled as such rather than presented as a `sacct` result. Use a fixed denominator of 96 physical cores for whole-job utilization. The aggregate 1350 GiB RSS guard must cover concurrent producer process trees. Distinguish sampled aggregate RSS from Slurm per-task MaxRSS and from a single process's high-water mark.

## Status

**PASS for the gated new submission.** The reviewed implementation and actual N4/N6 tests satisfy the fresh-g provenance, finite-window and independent algebraic replay contracts. The production pipeline runs the complete Linux N6 .95 smoke before starting N12 and stops on any failed check. This disposition is permission to execute the already-authorized experiment under those gates, not a claim that N12 has completed or is a CFT.

The parent owns deployment checksum closure and Slurm submission. Any physics/loader/verifier source change requires re-evaluating the corresponding evidence. The reviewer did not submit or alter any job.

## Final evidence and resolved findings

The final integer runner records both minimum producer request and actual request. It permits bounded tail retries at minimum k, k+4 and k+8, after hard numerical checks; a window-only exhaustion has exit code32. The pipeline selects an actual k40 source if k24 never completed, instead of manufacturing k24 metadata. When the k24 source is valid but target coverage is insufficient, it retains that source and computes separate k40 targets. All seven target angles remain required. The merge requires byte-identical run metadata and verifies eig/result/index digests; hardlinks do not rewrite producer data. Both producer children are waited and the resource wrapper cleans up surviving process-group members.

Derived source views now bind the full payload SHA and explicit original indices. The numerical verifier reconstructs the prefix and degeneracy closure from full energies, checks exact selected-row correspondence, and distinguishes the first omitted-state boundary from the gap between the last two selected states. Same-window Hermiticity uses view identity. Reverse CG checks align common original indices when raw payloads match. A k40 target with a different eigensystem is explicitly ineligible for this direct gauge-dependent reverse check; it is not reported as having passed it. This limitation is recorded and does not erase the separate half signed-CG or T14 checks.

Actual producer tests at g=.95 are in `code/half_tests/N4_final/new_g_tests.toml` and `N6_final/new_g_tests.toml`, with the driver `code/spectrum_tests_new_g.jl`. They verify unchanged original basis bytes and producer metadata, newly solved integer and both half eigensystems, matching payload/index/result counts, hard H/C2/orthogonality gates, and rejection of wrong-g checkpoints and old normalization. The integer ground energies change from4.176579185980534 to4.109854849562809 at N4 and from7.198807809887227 to7.097295144641244 at N6. Thus these tests exercise a genuinely different coupling. The N6 actual returned counts include24,25,26 and32; no downstream fixed-count assumption is used. Separate source-view tests pass9 view/closure cases and3 old-coupling rejection cases.

I independently reran the final CSV/TOML verifier on `N4_final_v2_post/current` and `N6_final_v2_post/current`. Reviewer-owned receipts are `reviewer_N4_independent_audit.json` and `reviewer_N6_independent_audit.json`:

| Test | Selected states covered | Independent checks | Result |
|---|---:|---:|---|
| N4, g=.95 |39/39 (10,9,10,10)|12602|finite-window numerical PASS|
| N6, g=.95 |40/40 (10,10,10,10)|18735|finite-window numerical PASS|

The replay checks calibrated vacuum Gram data, lowering-weighted K2, Q orthonormality, projected H and mixing residuals, source/target angular coverage, strict residual-aware energy guards, raw and projected OPE normalization, and explicit view/source identities. The complete-Hilbert N4 L1 exception is exercised rather than converting its absent frontier into a false failure. This is independent algebraic replay of exported matrices; original-H eigensystem residuals and solver provenance are separate producer checks.

I also ran `reviewer_summary_tests.py`: two actual N4/N6 final-summary replays plus12 synthetic corruptions, all14 expected outcomes PASS. Deliberate old g/package/eigenstate-import flags, incorrect runner/model, stale norm SHA, false reported fJ, wrong literal denominator, wrong signed reverse amplitude, large H residual, changed payload and changed CSV bytes are rejected. These deliberately corrupted fixtures are not scientific data and are deleted after testing; `reviewer_summary_tests.json` retains the evidence.

The actual fresh half fJ values are0.7344959678222664 (N4) and0.7506976895730748 (N6). Independent half/internal-T14 magnitudes differ from the raw integer component by1.9984e-15 and1.1102e-15, respectively. The summary verifies CSV SHA, both new half payload SHAs, exact current normalization, dynamic multiplet energies, residual bounds, and sqrt(3)/sqrt(2) amplitude ratios. The rank1 signed reverse is independently replayed. Rank0 reverse is checked in the pinned measurement runner but is not separately exported for Python replay; the independent T14 magnitude cross-check is retained and this scope is explicit.

The monitor receipt `receipts/monitor_linux_tests.txt` records all14 Linux tests passing, including six real process tests for short-lived waited CPU, simultaneous aggregate RSS, memory-cap cleanup, TERM forwarding, failed children and unavailable Slurm metrics. The reviewed wrapper uses96 physical cores, a1350GiB aggregate RSS guard,5-second process sampling,30-second sstat collection and final wait4. Aggregate peaks are sampled and may double-count shared pages; wait4 CPU includes descendants whose usage the pipeline collected by waiting. Neither sampled aggregate RSS nor wait4's individual-process high-water RSS is relabeled as Slurm MaxRSS. The batch explicitly requests task accounting every30 seconds.

## Reviewed source fingerprints

| File | SHA256 |
|---|---|
| run_tuned_spectrum.jl | b451780d497d28b4275abc69e26e41aec601fb9ed05a1879cf0341e94dfbe41a |
| half_tuned.jl | f2636fc26d3ddf28544f835ac3c3183681b5bcab9a7095b695c11b85a265041e |
| tuned_source_views.jl | d5950874313147cd459750d213f04ae3d68f3703093e6057b2b8b814d2416589 |
| tuned_postprocess.jl | 3563dc986f4b3cbf16a1457980ed1084fed053507d94d082710a7e8699eaec45 |
| tuned_current_kk.jl | f1182129297219698185ce94233dd6f5ff38fb919488ec5b560290f8e82ce97f |
| tuned_audit_targets.jl | f50464689ddf9654c54d6ebddeaef0e230f983597bbc6b5453209a725255e705 |
| tuned_verify_postprocess.py | f25346003c5196f12bce8e319ac28bd29e890c59daa3365ad9ac9cd4c24126f3 |
| tuned_final_summary.py | ad340be0be62b96c87126b24f42d8a16fccdaf1bb08fd1948650e6495dceb0ab |
| deploy/run_pipeline.sh | 3811ea205c5402a9f9fe61b1df7868ab0ab5d53ec9554518308100a5fe86f013 |
| deploy/resource_monitor.py | 621eba80a7282166bc72a1f8eddba40ab762c55d5617c053c053400740286105 |
| deploy/merge_spectra.py | 0f6a30299e7252578c1ac82cafcdb93b4b8dc65a0dc5fb1508db264315abb38d |
| deploy/submit.sbatch | a8a0b272ccaabe9172eaacf75856149f73d5bbcc1f618e3540130df1c9629f9d |

## Final incremental freeze review

The final verifier additionally replays reduced reverse matrices on their common original indices, with sqrt(3) and sqrt(5/3) rank factors and the signed reversal. It independently verifies both the error norms and reported index maps; different raw payload gauges remain explicitly ineligible. The final half helper itself now checks N, g and the normalization/source-run binding, including when called outside the CLI. I read these added checks and reran the existing actual exports: N4 12602 checks and N6 18735 checks PASS; all14 reviewer summary cases PASS with the final source hashes above. No eigenvector recomputation was needed for these verifier-only additions.

The final pipeline explicitly returns mkdir/copy/receipt-write failures even when the shell function is called in a conditional, and compares an existing basis-import witness instead of ignoring copy failures. Static review finds these changes strengthen failure handling without changing physics or process-wait semantics. The source fingerprint above is updated to this final pipeline. No remaining submission blocker. The user requested no continuing monitoring in this chat after submission; the job-local resource wrapper remains part of the submitted calculation.
