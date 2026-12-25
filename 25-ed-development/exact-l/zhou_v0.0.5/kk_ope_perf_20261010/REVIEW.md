# Independent review: KK/OPE segment-operator reuse benchmark

2026-10-10. Final disposition: PASS for the two gated small N8/N10 benchmark submissions below. This does not authorize a new N12 production run or establish EPYC/Xeon superiority. Reviewer owns this file only; no package implementation, old results or jobs are changed.

## Diagnosis supported by Job3243

The saved phase file reports KK L0→L1 operator construction1903.739300424s at12.77 average busy cores, and L1→L0 construction1872.007539749s at13.22 busy cores. Combined3775.746840173s is68.82% of whole-job5486.300358686s and75.60% of summed recorded production phases4994.400063303s. Both denominators are valid but different. The491.90s difference includes low-N smoke, verification and uninstrumented work; it is not measured JIT time.

The old runner rebuilds the same segment operators for each generator candidate in both directions. This is a concrete removable duplication. The current phase measurements combine segment construction with composite recoupling, so they do not yet identify the removable portion. Removing the entire old reverse construction would give only an ideal whole-job speedup around1.52, before accounting for irreducible reverse composite construction and new reuse bookkeeping. Do not promise this bound as measured performance.

Reading the exact frozen source shows serial loops across segment/decomposition entries. Within a segment build, native-thread operations and BLAS contractions are largely sequential. Native8 plus BLAS64 does not by itself establish512 simultaneous threads or oversubscription. Low occupancy can reflect serial control, uneven block sizes, memory traffic or inefficient native/BLAS stages; assigning a dominant cause beyond repeated construction requires the proposed separate measurements.

## Sharing semantics and mutable objects

I inspected exact `seg_operator.jl` SHA a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6 and `comp_operator.jl` SHA93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600 from the approved package673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1.

For the00 L0↔L1 pair, both composite spaces use the exact same ordered segment bases [sg0,sg0]. A candidate's segment matrix depends on these bases and its CoupleDecomps, not the composite total angular momentum. Therefore one SG per candidate can serve two separately constructed directional CompOperators. Each direction still needs its own connectivity, recoupling matrices, work list and coefficient vector. Do not reuse one CompOperator by editing its source/target fields or assume the reverse composite matrix equals its transpose without the validated reduced angular factor.

Both SegOperator and CompOperator are mutable, but the inspected composite constructor/application read SG fields rather than mutate them. This makes explicit in-process read-only sharing plausible, not automatically thread-safe in all uses. Required checks:

- Construct distinct op01 and op10 objects whose sgop references intentionally share the one SG for that candidate. Candidate1 and candidate2 remain distinct physical decompositions.
- Keep the same ordered basis identity, complete cpd, p_rng, ident_seg, full_mat, element type, generator/source versions and phase convention. Equal dimensions or equal N alone do not establish compatible SGs. No new general-purpose persistent cache is needed for this bounded experiment.
- Verify defined SG structure/matrix contents are unchanged after both composite builds and actions. Some elmat channel slots are intentionally unassigned by angular selection; a digest must include assignment masks and defined entries rather than reading uninitialized slots.
- Preserve all inputs and previously returned outputs. Verify a subsequent action does not overwrite an earlier result. SG lifetime must extend through both directions; record peak memory because it remains resident longer, even if duplicate allocation is removed.

Do not combine this first experiment with new outer concurrency. The frozen CompOperator action changes process-global BLAS threads to1 and restores the previous value in finally. Concurrent outer actions or simultaneous build-policy changes can race even when SG arrays themselves are read-only. Use sequential direction construction/actions with joined internal workers. Any later outer-parallel experiment needs separate control of these global settings and independent acceptance.

## Bounded numerical acceptance

N6 uses actual saved same-g eigenvectors and the exact serialized old basis. Compare baseline repeated SG construction against shared SG using identical candidate terms, coefficient normalization, vectors and worker policy. Independently check every output-vector entry, projected matrix entry, full candidate image Gram and signed reduced conjugacy M10=-sqrt(3)M01†. Include actual Gamma0 vacuum/phi normalization and the previously validated leading OPE ratios. Preserve raw basis/vector hashes and show that no eigensolve or producer relabeling occurred.

For N8/N10, fixed-seed representative vectors are useful operator equivalence/performance probes, not eigenstates or a primary/OPE spectrum calculation. Record actual input vector hashes as well as seeds. Use at least two independent input vectors per relevant source space, full-vector norm and maximum-entry errors, projected matrices and Grams. Independent baseline/shared operator applications are decisive; a matching scalar checksum alone is insufficient. Report both absolute and relative errors, with a predeclared numerical gate such as relative norm1e-10 and a separately appropriate near-zero absolute tolerance. The calibrated candidate combination must also be tested because large opposite coefficients can amplify small construction differences.

Do not infer physical signed-CG identities from unrelated random projections: the forward and reverse projections must use the same paired test vectors/bases. Numerical tolerances verify implementation equivalence; they do not establish that random vectors have definite energy or C2.

## Timing and hardware comparison

Each ABBA trial must start with new SG/operator instances. The shared path builds once per candidate within that trial; it must not reuse SG from a preceding trial. Use identical initialization, input loading, warmup, number of actions and projection work. Keep correctness checks outside the timed region equally, or explicitly include the same checks in both. A shared path must not omit the reverse action and substitute inferred output merely to appear faster.

Record segment construction, forward composite construction, reverse composite construction, action, projection/Gram and comparable total times separately. Separate first-call/JIT-inclusive timing from warmed timings and loading. Warm both strategies and code paths before warmed ABBA. Report both A1/B1 and A2/B2 ratios rather than only a pooled best observation. Run no competing benchmark processes on the same node. A practical adoption gate is preserved numerical accuracy, no material total-time regression, and a repeatable shared-construction gain in both ABBA comparisons; marginal noisy differences should remain inconclusive.

The proposed bounded native/BLAS policies (4,32),(8,16),(16,8),(32,4),(64,1), plus the original(8,64), are stage policies, not products of simultaneous workers. At each policy compare baseline/shared on the same hardware first. Report fixed-policy EPYC/Xeon comparisons separately from each host's best measured policy. Validate a selected policy on an independent repeat rather than comparing only the minima of different sweep noise.

For EPYC9755 versus Xeon, use the same N, basis, vectors, precision, package/runtime/BLAS versions, candidate list, source code, policy, warmup/repetition count and timed phases. Capture actual CPU model, available physical-core IDs, socket/NUMA topology, affinity, memory placement policy and exclusivity. Balanced64 physical cores must be established from topology, not logical CPU numbering; avoid SMT siblings. Shared-memory first touch can affect the result, so use the same documented initialization/placement protocol. Cross-host ISA dispatch and memory topology are part of the hardware result, not an isolated operator-algorithm effect.

Report wall time as the primary outcome. Give average busy cores plus utilization against the64 selected benchmark cores and separately the whole256-core EPYC denominator, clearly labeled. For Xeon use its actual whole-node physical-core count. Neither a higher utilization fraction nor a lower absolute RSS alone establishes a speedup. N8/N10 results can guide an N12 execution choice but cannot prove N12 wall time or memory fit.

## Next acceptance step

Review the final benchmark code against the contracts above, then inspect actual small-N numerical evidence and paired timing receipts. Existing physics package/source hashes remain unchanged. Only after those results should the parent consider adopting shared construction or selecting EPYC for the next authorized calculation. Reviewer performs no submission.


## Initial executable review

The saved candidate diff is limited to an in-process cache of the exact two generator terms/SG arrays, reuse by the two independently constructed directional CompOperators, reset at run entry and release after the reverse edge. Existing raw-edge resume logic remains ahead of construction, so it does not manufacture computation or alter old receipts. The candidate verifier changes only its producer-filename pin. This preserves the physical operator and package.

The benchmark currently contains full candidate image arrays, projected matrices, candidate Grams, paired-vector reduced conjugacy and real returned-output preservation tests. SG digests correctly inspect assignment masks and defined matrix entries. Baseline/shared source and array identity must also be enforced by the pending external comparator. Actual N6 and representative N8/N10 evidence are still required before acceptance.

Necessary review findings sent to owners: spectrum-free representative cases must not unconditionally call an eigensystem-dependent OPE check; projection telemetry must report the BLAS policy actually used instead of the restored value1; compare the calibrated candidate combination as well as separate candidate arrays; show GC-inclusive as well as compute-only timing; avoid random-input generation under variable measurement thread policy. None requires a package/kernel change.

The affinity script excludes SMT siblings and declares default first-touch memory placement. Before final release, validate the actual selected socket counts after per-NUMA selection, since equal counts per NUMA group alone do not imply equal counts per socket on asymmetric exposed topology. Validate allowed affinity inside the actual Slurm allocation, not just an unrestricted SSH shell. A topology-gate failure is a launch failure, not a performance result.


## First local N6 array replay (before final telemetry freeze)

I independently invoked the external comparator's read-only numerical functions on N6_A1/B1/B2/A2 actual arrays. Both paired comparisons pass with maximum scaled full-array errors5.93405e-18 and5.84537e-18. Signed reverse errors are below2.86e-18. All four runs reproduce normalization0.3048120012541771, f_phi_phi_S=0.16196791014485695 and f_phi_phi_T14=1.151550282822708.

The two warm matched-core ratios are1.9251 and2.1451; cold ratios1.0549 and1.0429. These are local small-case measurements using the then-current core-only timing definition, excluding explicit GC/validation/I/O. They validate the shared-SG concept but do not select EPYC versus Xeon or predict N12 wall time. The benchmark source actually exercised is `696c1f29cce00aee3f287befa5f932d641a2fc71e8758298a7118d000afe1313` with native2, BLAS2, action2 and Julia pool4. Final telemetry/scope changes require a new or explicitly version-qualified receipt; these measurements must not be relabeled as produced by later code.


## Final frozen-code review and submission disposition

**PASS for the two small experimental benchmark jobs only.** The frozen changes preserve package673, segment buildera02 and composite kernel937. The candidate remains limited to per-run same-SG sharing, two independently built directional composite operators, and release before later Gamma work. The verifier's producer pin names the actual candidate file; no old producer hash is spoofed.

All initial implementation findings are resolved: input generation uses fixed BLAS1; entry/exit thread policies are recorded and projection starts under its selected BLAS policy; real returned arrays/input preservation and SG defined-entry immutability are tested; missing or incomplete spectra at N>6 generate explicit representative-probe OPE-skip status, while low-N OPE cannot silently skip; comparison checks exact paired input hashes, complete output arrays and a large opposite-coefficient numerical stress combination. The latter is correctly labeled a numerical stress test, not the physical N8/N10 calibration. The actual candidate full OPE test separately uses the true N6 calibrated coefficients.

I independently invoked the frozen comparator's read-only certification and paired-array functions on final N6_A1/B1/B2/A2. Both pairs pass, with maximum scaled full-array errors5.713440099123801e-18 and4.469044724050755e-18. Warm compute-only speedups are2.013405 and1.907441; including explicit cleanup GC they are1.644597 and1.557333. These are local N6 measurements, not projected N12 or cross-hardware results. The GC-inclusive result makes the lifecycle cost visible instead of attributing the entire core-only gain to end-to-end performance.

I independently checked the baseline/candidate SHA and every CSV cell for all90 physical exports in `benchmark/tests/N6_candidate_comparison.json`. They pass with worst scaled cell difference3.692792599485628e-15. The retained receipt records true calibrated-combination errors2.13206e-16 and1.83056e-16. The actual candidate full pipeline also passed its independent extended verifier. Original basis/eigenvector provenance and physical generator normalization remain unchanged.

The eight deliberately corrupted comparisons were rejected: projection, full image Gram, reverse projection/CG, OPE magnitude, forbidden low-N OPE skip, missing SG immutability gate, changed input digest and changed source provenance. These are synthetic rejection tests. The corresponding evidence is `benchmark/tests/N6_final_ABBA.json`, `negative_verifier_tests.json`, `N6_candidate_comparison.json`, and `N6_candidate_full/independent_verification.json`.

### Deployment and scope

`run_bench.sh` executes same-policy native8/BLAS64/action64 ABBA at N8 and N10 on each node, then runs a bounded shared N10 policy sweep. Native4/8/16/32/64 at fixed BLAS32, plus native8 at BLAS1/16, are compared with the native8/BLAS64 reference. Action workers remain64. `compare_policies.py` requires the same physical identity and full arrays while allowing worker-policy changes; its best-observed policy is explicitly descriptive because non-reference policies have a single fresh process with cold/warm passes. Close rankings require later confirmation rather than automatic production adoption.

The revised affinity selector verifies64 distinct physical cores and32 selected cores per socket after NUMA selection. The Slurm topology check remains fail-closed if the allocated cpuset cannot supply the intended layout. Each job is exclusive, bounded to128G with a120GiB RSS guard, and requests only the reviewed N8/N10 experiment. Whole-node monitoring denominators remain256 for EPYC and96 for Xeon; the selected worker pool is64 on either host. No new spectrum or N12 computation is submitted by this workflow. Cross-host conclusions must compare the same fixed-policy work and verify recorded raw-input identity and topology; separate tuned-policy rankings are not an isolated hardware or algorithm claim.

### Final reviewed fingerprints

| File | SHA256 |
|---|---|
|benchmark/kk_share_bench.jl|06570c20773e79d66774b79b94ca80a6f71023f61347c1a20d0152d531362de3|
|benchmark/compare_share.py|6f5136dfa4c6598aec49237285b8153c824a2dd5dba59d0ab87f1a9eb2784ca2|
|benchmark/candidate_extended_ope.jl|47451eaebf2d7aac17566de2712df9743a2aa969c13415fc7b9fa66e2b7ecf50|
|benchmark/candidate_verify_extended.py|8902940abbcdcede264a7808afbb6e41b59d91084647f446ca2216a9b00ffad1|
|deploy/run_bench.sh|14564f706f25db69dbd84df55b6213181aab68fb5779825cde3cf36099d1bf38|
|deploy/compare_policies.py|ec9f3c6269f1f910e7eb870204e90e162933bf7ff37d378172dab204c4e251b1|
|deploy/balanced_affinity.py|6605873783597257d6e9588461c33d625a1bfab21065205ccaf6b4ae2a495aa2|
|deploy/benchmark.sbatch|4155934f7a24923b026da448188c39a24f0b4ef3ee707a500e6f01f64785722c|

No remaining blocker to the gated small benchmark submission. Performance adoption and any new large N12 run remain outside this review disposition.


## Completed cluster benchmark: final results acceptance

**ACCEPTED: completed small-scale results from jobs3260/3261.** Both node logs reach `SMALL_SCALE_KK_OPE_BENCHMARK_COMPLETE`, and the supplied completion receipts report exit0. I independently recomputed the N10 matched phase totals from individual `result.toml` files, rather than copying the analysis summary. Warm totals include explicit cleanup GC once, in addition to incidental GC already charged inside core timers. They exclude loading, validation/checksum/export and the auxiliary Gamma0 test, so they are not whole-process elapsed times.

| Node | Baseline median, seconds | Shared median, seconds | Ratio | Both ABBA pairs faster |
|---|---:|---:|---:|---|
|EPYC9755|92.2962431025|45.7842043025|2.0158970656|yes|
|Xeon8488C|106.9251520620|50.9096892605|2.1002908015|yes|

There are two observations per ABBA arm; these medians and paired differences are descriptive, not confidence intervals. At the fixed native8/BLAS64/action64 policy, the Xeon/EPYC shared N10 wall-time ratio is1.1119 (EPYC takes about10.1% less wall time). N8 instead favors Xeon for the warm shared workload. Thus neither architecture is a universal winner, and the comparison concerns the measured software/CPU/memory-placement configuration.

I checked `receipts/cross_node_replay.json`: all four recorded N8/N10 B1/B2 cross-node cases pass full-array replay with maximum scaled discrepancy6.691971272246693e-18. All recorded random inputs and projection bases have identical SHA across hosts. The helper explicitly permits the recorded CPU-name difference (`generic` on EPYC, `sapphirerapids` on Xeon), while retaining physical/input identities; the within-node verifier was not weakened. Both thread-policy comparisons also pass all eight policies with maximum reported full-array scaled discrepancy9.820636162453199e-17.

### Descriptive thread-policy results

EPYC shared N10 native8/BLAS16/action64 takes25.206892440s; native8/BLAS32/action64 takes25.214538755s. Their difference is0.007646315s, only0.0303%, so treat them as tied within this experiment. Xeon's smallest single-scan value is native4/BLAS32/action64 at26.176373662s. Relative to each node's baseline median, these observed candidate times yield3.66155x and4.08480x, respectively. This combines SG/term reuse and changed thread policy, with a single observation for each alternative. It is not a statistically unique optimum, a pure sharing-only speedup, or an N12 prediction. Repeating a prospective policy remains appropriate before relying on close rankings.

The sharing candidate also avoids repeated generator-term creation. The earlier approximately1.52 ideal ratio applied only to hypothetically eliminating the old reverse **operator-construction timer**. It is not a general upper bound for the full candidate because original N12 term creation occurred outside those timers. The N8 breakdown, where SG time is a small share but term creation is substantial, reinforces why stage attribution matters.

### Auxiliary Gamma0 and memory scope

The four-anchor Gamma0 SG build at N10 changes from2.064822272s in EPYC B1 to0.244228900s at8/16, and from2.030547667s in Xeon B1 to0.322213322s at4/32. These exact phase values were independently read. They establish sensitivity of this auxiliary stage to thread policy; they are not timings or speedups for the complete16-channel OPE pipeline.

For capacity, old N12 Job3243 reports Slurm maximum-task/cgroup memory170514137088 bytes=158.803665GiB. Its sampled process-tree RSS peak is separately92.898418GiB and wait4 individual-process high-water value92.896954GiB. Do not substitute one metric for another. In the new fixed-policy N10 ABBA, maximum recorded process HWM does not increase under sharing: EPYC5.53416→5.27917GiB, Xeon4.77580→4.33436GiB. Some thread alternatives differ (for example EPYC8/32 has6.76658GiB), so this is not a claim that every policy or N has lower memory.

Together, the prior actual N12 footprint and current lifecycle tests make an EPYC9755 node with350GiB memory a reasonable candidate for a separately controlled run of the **same serial workflow and already validated saved windows**, with its aggregate memory guard retained. This is a capacity recommendation with headroom, not a measured optimized-N12 peak or a guarantee. Wider spectral windows, new eigensolves, larger saved-vector sets, concurrent processes or different operator residency require separate assessment. This review submits no further job and does not authorize a new large run.

### Final evidence bindings

The accepted analysis summary is `analysis/cluster_summary/benchmark_summary.json`, supported by per-trial receipts under `receipts/cluster/results` and `receipts/cross_node_replay.json`. Runtime/deployment sources were not changed during this final review.

- `analysis/cluster_summary/benchmark_summary.json` SHA256 `93028fb8f1018ecb3eb67073743b6fcd196c6df45f658679ba1aadb7b0e07d67`.

- `receipts/cross_node_replay.json` SHA256 `012764f1002ca78c3e25de657115a47d804331b6d1ddaa0e730b59ada9f25647`.

Final result interpretation accepted with the explicit workload, timing, statistical and capacity limits above.
