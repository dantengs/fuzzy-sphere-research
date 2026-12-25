# N8/N10 CPU diagnosis and controlled tests, 2026-10-05

The user requested delegated CPU-utilization work and actual N8/N10 tests. Four bounded workstreams cover segment assembly, the physical A/B harness, independent review, and allocation diagnosis. This is an extension of branch `zhou_v0.0.4`; existing N12 jobs and source packages are not edited.

## Submitted experiments

- **Job3074**, `example-node-384-1`: isolated tiled segment builder, remote `/nfs/work/researcher/Zhou004_CPU_AB_20261005`.
- **Job3075**, `example-node-384-4`: isolated typed CompOperator kernel, remote `/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005`.

Both initial queue checks confirmed RUNNING. Each node is exclusive with350GiB requested and330GiB protection. Each experiment testsN8 in A/B/B/A order, requires independent numerical acceptance, and then testsN10 in the same order. The workers use64 balanced physical cores so kernel policies fit the measured useful range; the utilization denominator remains the full256-core exclusive allocation. Changing the Julia pool/affinity from Job3068's256 to64 is common to A and B; comparisons directly against3068 would therefore include another variable.

## Measured starting point

N12 Job3064 reached its72-hour walltime. Its seven completed monitored stages cover99.94% of the allocation duration:25.47 mean busy cores,26.54% of96 physical cores,660.19GiB maximum individual-process RSS. Full integer/current KK numerical replay passed; the half-sector L1 and final OPE extraction remain unfinished. These resource totals do not certify a CFT interpretation.

N10 tuning Job3068 completed its finite-N root criterion at g=.9437 in a bracket[.943651,.9437]. Its475.54s monitored scan averaged45.57busy cores,17.80% of the exclusive256-core node, with7.36GiB maximum RSS. Actual selections were buildnative1/BLAS32 and ground/current/stress actions16/64/32. More requested threads are not automatically faster.

Detailed receipts show36.51s explicitly measured segment construction versus210.61s inclusive preparation, leaving164.11s outside child-stage timers. No specific cause is assumed for that gap before finer measurements. H callbacks occupy106.85s of158.33s outer eigensolver timing(67.49%); GC is42.64s of157.08s inner eigensolver stages and overlaps that walltime. Local N8 allocation profiling points to repeated matrix-action allocation, with about91% of measured eigensolver allocated bytes in H callbacks. These percentages have different denominators and must not be added.

## First controlled candidate

The historical C-prime tiled segment builder is isolated in a copied package. Only `src/so3lver/core/seg_operator.jl` changes. Baseline source tree5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b; candidatee251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1; CompOperator stays192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da. The candidate's earlier N4/N6 tile/CG-fallback tests passed; current N8/N10 acceptance requires the new full tests.

The batch runs N8 thenN10, each in fresh-process A1/B1/B2/A2 order on the same exclusive EPYC9755 node. Both variants use64 Julia threads bound to64 distinct physical cores across sockets, matched nativebuild1/BLAS32 and action16/64/32. Whole-node utilization retains256 as denominator. Each process records a cold build, a fresh warmed rebuild, full H/C2 actions, low-spectrum Locked/ordinary comparisons, and rank1 generator images. The baseline A2 also applies original H/C2 to both candidates' saved Ritz vectors.

Independent Python/NumPy verification checks raw-array hashes and all entries, original-H residuals, orthogonality, Casimir anchors, frozen input energies, and closed spectral subspaces with phase/degeneracy tolerance. N8 must pass before N10 runs. Matched named phases determine performance conclusions; A2 contains extra cross-validation, so its whole-process walltime and RSS are not an equal-work speed comparison. Peak RSS cannot be corrected by subtracting a later phase.

Deployment root: `/nfs/work/researcher/Zhou004_CPU_AB_20261005`. The planned batch requests exclusive `example-node-384-1`,350GiB,12hours, with330GiB RSS protection. N8 basis is generated once with the frozen package atg=.9437; N10 uses a protected snapshot of the existing frozen basis. Candidate code, source audit, test receipts and job receipts are preserved separately.

No candidate speedup, successful N8/N10 result, or complete solution to low CPU utilization is claimed before the corresponding measurements. A separate focused matrix-action allocation candidate may be evaluated after its own small-system and independent checks; it must not be conflated with the one-file segment-builder comparison.

## Separate allocation candidate and preflight evidence

The allocation experiment changes only `comp_operator.jl`, preserving the original segment builder. It moves contraction/accumulation through a typed function boundary and uses indexed in-place accumulation; it preserves fresh returned vectors, per-worker private scratch, channel ownership, ordering and the original9j cutoff. Source tree `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1`, CompOperator `93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600`.

A corrected same-basis N8 ground-block unit test passed two full H/C2 images (scaled error<=1.87e-16), Locked/ordinary spectra (energy difference<=1.07e-14), closed-subspace comparisons, original-output preservation, and real/complex kernel tests. Warm local H median allocation fell1,567,878→79,446bytes(94.93% reduction); the measured111-call solve allocation fell190.23→24.98MB(86.87%). Local H median walltime was1.276× faster and one solve1.121× faster. These are specific small-block results, not N10 or whole-job speed guarantees. An earlier test using independently generated bases was rejected and is explicitly excluded from acceptance.

The original tiled test harness passed a final four-process N6 run, including full rank1 generator images and original-H/C2 actions on candidate Ritz vectors. Its final source SHAs are893dc64a32301c147b6cb7d33201466e3071941efd51176c4f636b1e970fa6a1 anddf237678ac63b581a4de7011794d61a69f3904af711a8708061c4f834c1418ee for harness/verifier. `generate_comp_profile.py` creates the second experiment by changing only exact candidate identity pins and permitting precisely the reviewed CompOperator hash difference; numerical tests and crosschecks remain unchanged. Independent review accepts both isolated test submissions; production adoption remains pending actualN8/N10 evidence.
