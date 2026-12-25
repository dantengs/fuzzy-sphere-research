# Independent review: N8/N10 CPU A/B experiment

2026-10-05. Scope: isolated testing of a one-file segment-operator candidate against the frozen physical implementation. Existing N12 jobs/checkpoints are not modified or resubmitted by this workstream. This reviewer owns this report and `reviewer_*` artifacts only.

## Measured baseline versus diagnosis

Copied Job3068 telemetry records 475.539349 s total wall time, 21,669.613834 CPU seconds, 45.568498 average busy cores, 17.800194% of the allocated 256 physical cores, and 7,717,368 KiB peak individual-process RSS (~7.36 GiB). These are measurements, not proof that additional threads improve elapsed time.

Independent aggregation of the saved stage TSV gives:

| Scope | Wall seconds | CPU seconds | Mean busy cores |
|---|---:|---:|---:|
| prepare_all (inclusive) | 210.607929 | 11538.906899 | 54.79 |
| sum of pair/space/composite child stages | 46.495842 | 1353.867523 | 29.12 |
| unassigned difference inside preparation | 164.112087 | 10185.039375 | 62.06 |
| 12 eigensolver stages | 157.085406 | 7668.478451 | 48.82 |
| 12 H-validation stages | 5.233303 | 260.970602 | 49.87 |
| 12 C2-validation stages | 7.232770 | 319.176384 | 44.13 |

Preparation's unassigned difference includes work outside the nested timers and possibly first-call compilation; its attribution to JIT, `build_terms`, cache setup, BLAS, or another cause is an inference until separately measured. It is not evidence that a particular segment kernel alone caused the total runtime. Inclusive parent and child stages must not be summed as disjoint work.

The baseline selected build-native 1/BLAS 32 and ground/current/stress action workers 16/64/32. A candidate should be judged by elapsed-time improvement under clearly stated thread policies, not by forcing all 256 cores busy.

The four explicitly timed pair H/C construction stages sum to 36.513032 s, only about 7.68% of the full 475.539349 s process. Eliminating only those stages would cap whole-process speedup near 1.083× if all other costs stayed fixed. This is an Amdahl accounting boundary, not a performance prediction. A larger measured gain would require attribution to additional preparation/compilation, memory, or solver effects rather than crediting these four kernels alone.

## Practical A/B acceptance contract

1. Verify the original package tree against the frozen SHA and the candidate against its own SHA; enumerate the exact source diff. Only the approved `seg_operator.jl` may change. Never present the candidate as the original source hash. Bind the runtime, source model/helper SHAs, complete saved basis, coupling, seeds, and explicit thread policy.
2. Preserve N8/N10, half filling, the same Hamiltonian at g=0.9437, corrected even-N C2 density phase +0.5, and identical segment/composite coordinates. Operator-construction optimization must not change density/pairing normalization, recoupling factors, 3j-zero fallback, particle signs, angular components, or retained basis columns.
3. Separate fresh-process full setup/build time from a warmed full rebuild. Use matched warming on both variants and avoid presenting cached compilation or a small cropped probe as a whole-build speedup. Report any variant-specific thread optimization separately from fixed-policy A/B comparisons.
4. Validate full H and C2 output vectors on identical normalized inputs; hashes alone or a few scalar expectations are insufficient. Use more than one deterministic input where feasible. Record absolute and scaled errors and reject nonfinite outputs.
5. Compare the requested low spectrum, actual returned counts, absolute original-H residuals, orthogonality and C2 diagnostics. Candidate residuals against only the candidate H cannot exclude a wrong Hamiltonian. At degenerate boundaries, compare closed common spectral subspaces/projectors instead of demanding equality of arbitrary eigenvector signs or rotations. Do not truncate a degenerate cluster and call its subspace complete.
6. If KK generator images are included, retain the validated local generator and pairing phases unchanged and compare full images/overlaps; do not treat an H/C agreement test as a KK normalization test automatically.
7. For bounded outer parallelism, avoid changing global BLAS settings concurrently inside workers and avoid uncontrolled nested thread multiplication. Report outer/native/BLAS thread counts together, plus allocations/GC and peak process RSS.
8. CPU fraction uses the fixed physical-allocation denominator 256. Higher utilization is not an acceptance criterion; wall time, numerical agreement and bounded memory are. One isolated timing is evidence for that run, not a universal performance claim; warmed repeated/order-balanced comparisons are preferable for a speedup claim.

## Status

Initial contract and baseline diagnosis are complete. Independent source-tree hashing confirms the tiled candidate differs only in `so3lver/core/seg_operator.jl`: baseline `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`, candidate `e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1`. Inspection finds the original angular factor and m=1 fallback preserved, with source/destination slices defined by the same segment pointers. The harness and small-N gate are accepted below; actual N8/N10 cluster equivalence and speed remain to be measured.

## C-prime harness: final pre-submission disposition

**PASS for the isolated N8/N10 ABBA experiment; not acceptance for production adoption.** The reviewed harness SHA is `893dc64a32301c147b6cb7d33201466e3071941efd51176c4f636b1e970fa6a1`, and the full-array verifier SHA is `df237678ac63b581a4de7011794d61a69f3904af711a8708061c4f834c1418ee`.

The earlier basis-origin check was corrected: only the frozen normalized source hash or its known Windows-native equivalent can identify the input basis; a candidate's own hash cannot be substituted. Source run/basis runner identity, exact runtime, coupling, deterministic inputs and worker policy are compared. Fresh-process cold preparation and a full warmed reconstruction are separate. The helper/physical module and generator remain unchanged. Closed eigenvalue clusters are compared through overlap singular values, not arbitrary individual eigenvector signs.

The final actual N6 ABBA files are `code/tests/frozen_N6_A1`, `B1`, `B2`, `A2`, with `frozen_N6_comparison.json` and `frozen_N6_summary.json`. An independent reviewer NumPy replay read and rehashed all raw manifests, checked the common basis SHA `639ca48406bc37467ed101deb29bb6bf9b613d63f57e9ae6957cbcac07c63008`, and recomputed complete H/C2/rank-one action differences and original-operator residuals:

- Maximum complete action scaled error: `2.308549806170665e-16`.
- Maximum original frozen H residual on candidate Ritz vectors: `4.960799195559529e-10`.
- Maximum original frozen C2 residual through the candidate anchor: `1.2509963223898697e-12`.
- The harness verifier also records maximum A/B energy difference `4.80e-14` and minimum closed-cluster overlap singular value `0.9999999999999732`.

The final A2 applies its resident **baseline** H/C2 to every candidate Ritz column from B1/B2, bound by raw-vector and manifest hashes. This cross-check runs only after all matched KK/action phases, so its additional work does not change preceding benchmark history. Its whole-process wall/CPU and peak RSS nonetheless contain extra work and cannot be directly used as an equal-work A2/B2 total speedup or memory ratio. Compare matched phase timers and keep the extra validation cost separate.

The local N6 warm-build ratios were about 1.189 and 0.839 in the two directions: **no consistent local speedup is accepted**. The experiment uses 64 Julia threads and 64 pinned physical cores inside a 256-core exclusive allocation, with CPU fraction still divided by 256. This differs from Job3068's 256-thread pool/affinity, so a direct old-to-new whole-process ratio would also include pool/GC/affinity changes and would not isolate the segment patch. N8/N10 cluster measurements must determine benefit under the matched policy.

## Separate composite-allocation candidate

A second candidate is being considered separately after direct N8 ground-block profiling attributed about 91.35% of sampled/recorded eigensolver allocations to H callbacks. It changes only `comp_operator.jl`; it is **not** a combined C-prime patch. Current candidate tree SHA is `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1`, composite file SHA `93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600`, with the original segment builder unchanged.

Static inspection of its typed contraction/accumulation helper found fresh output allocation, per-task scratch ownership, disjoint destination ranges, 9j cutoff and contribution order preserved. UnitRange indexing and destination offsets are consistent. An initial cross-process test independently rebuilt segment bases, so identical coordinate vectors were not proof of identical physical inputs; that comparison is not acceptance evidence.

The corrected test uses the exact same serialized baseline basis, SHA `b7194d0d259a1623fbac803076f3eef54d7028f1d0c7af57424bbba25c97d985`, in `allocations/baseline_n8_shared` and `candidate_n8_shared`. Independent reviewer replay of their raw arrays and eigenvectors confirms:

- Both deterministic input vectors are identical in those shared coordinates.
- Maximum full H/C2 scaled error is `1.867799501731364e-16`.
- Maximum ordinary/Locked cross-variant energy error is `1.0658141036401503e-14`.
- Both seven-state closed subspace comparisons have singular-overlap error ≤`2.6645352591003757e-15`.
- Recorded unshifted own-operator residual/orthogonality gates pass, and fresh outputs/previous-result preservation are recorded true. The broader experiment still performs original-baseline H/C2 cross-application to candidate Ritz states.

The corrected local N8 ground-block evidence records median H-action allocations dropping from 1,567,878 to 79,446 bytes (~94.93%), and one timed eigensolve's allocations from 190,233,184 to 24,977,780 bytes (~86.87%). Both solves used 111 H calls. Median action timing changed from 0.9214 to 0.7220 ms, and the single eigensolve pair from 0.23784 to 0.21219 s. These are local four-thread, one-block observations with no order-balanced eigensolver timing; they are not an N10 or full-pipeline speedup guarantee.

**PASS for submission of the separate composite-only N8-fail-closed-then-N10 ABBA experiment; not production adoption.** The generated profile was independently diffed against the reviewed C-prime harness. Changes are limited to exact candidate tree/segment/composite identity pins and the explanatory source label. The comparator removes the cross-variant equal-CompOperator assertion only while adding exact baseline/candidate CompOperator SHA assertions. All physics, full-array, solver-policy, closed-subspace and original-A2 cross-check logic is unchanged. Profile hashes are `e2f77af057d456a1fd53324fc8b0c76a3657d94c4c4fc025f0f23807eba07c3c` for `physical_ab.jl` and `6e0fde8e64a11c991648be0beb96ab2470167430254695d7a9e14aa0212111d8` for `compare_ab.py`.

This metadata-only harness adaptation plus the corrected shared-basis unit gate does not require another four-process N6 repeat before the isolated experiment. It does require the actual N8 test to pass before proceeding to N10. No allocation or timing result from this candidate should be credited to C-prime, and neither candidate is adopted solely by this pre-submission review.
