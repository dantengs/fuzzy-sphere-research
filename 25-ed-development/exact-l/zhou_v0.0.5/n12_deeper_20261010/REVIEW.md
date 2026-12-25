# Independent review — deeper N12 spectra and OPE using verified v0.0.5

2026-10-10. Final review: accepted for the gated submission below. This task authorizes a new bounded N12 computation at g=1.0092383457693275 on the1.5TB node. It does not authorize importing the new N11 CPU branch or claiming three scalar primaries. Reviewer submits no job and changes no implementation.

## Concrete approach under review

Reuse the accepted v005 spectrum runner and physical package673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1, CompOperator93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600 and segment buildera02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6. The proposed shared OPE candidate is the already tested file47451eaebf2d7aac17566de2712df9743a2aa969c13415fc7b9fa66e2b7ecf50, with verifier8902940abbcdcede264a7808afbb6e41b59d91084647f446ca2216a9b00ffad1. No N11 PairContext, new indexed cache, new solver policy or checkpoint-import acceptance mechanism is needed here.

New minimum-k40 eigenvectors come from the old runner, using only the immutable g-independent old basis. Actual returned count may exceed40, including the old bounded boundary retries44/48. Keep minimum request, actual request, actual count and original column indices distinct. New payloads must retain their actual new producer identity; old basis payloads retain their old metadata and SHA.

The agreed gauge route is to compute an entirely fresh main postprocess in the new eigenbasis: raw generator matrices, calibration, normalization, Q and OPE. The shared extension then consumes this fresh same-gauge main postprocess. Do not reuse old k24 operator matrices, Q, fitted state indices or phase choices simply because energies/N/g match. This route avoids an untested cross-gauge mapping adapter. Historical tuning energies may provide independent anchor cross-checks, but cannot replace new states or new matrix elements.

## Required acceptance

- Exact source pins and unchanged package/model/phase convention; deployment manifest must cover the actual copied runner, helpers, profile, candidate and verifier. No merely renamed old producer SHA.
- New spectra must pass the old runner's finite/sorted/count, norm, orthogonality and absolute H/C2 residual checks, with explicit terminal closure or the existing complete-Hilbert exception. Do not relax the old tolerances or rewrite producer metadata to claim a different k.
- Full producer payload identity and source-view identity stay separate. The old main postprocess selects prefix10 plus complete boundary clusters; its all-selected-sources coverage does not mean every saved k40 state has full lowering coverage.
- For the full saved scalar tower, preserve every raw matrix-element row with original index, energy and C2. A high state outside the certified target frontier stays unresolved. Missing angular coverage is not zero. Higher L1 total K2 still requires all L0/L1/L2 lower targets, even if its L1→L0 branch has been measured.
- New same-gauge calibration and norm must bind to the new run/payload SHA. The extension's old-post argument refers to the newly generated main postprocess, not the historical k24 output. Raw/projected ratios and their normalization conventions remain distinct.
- The unchanged independent extension verifier must replay full matrices/Grams, low-K2 subspaces, embedded Q, projected H/mixing, signed reverse factors, scalar/spin2 ratios, leading-channel regression against the fresh main postprocess, and all artifact SHA bindings. Numerical agreement must not imply exact CFT identities or physical parity.
- Actual N6 at g=.95 must perform a new k40 solve from the old basis, fresh mainpost and shared extension, followed by independent replay. A synthetic sign flip alone is insufficient for this new-eigenbasis path. The planned remote low-N gate should run before the expensive N12 solve, with nonzero failure propagation.

## Resource and deployment scope

The relevant old spectrum-stage memory evidence is Job3101's sampled aggregate peak466639527936 bytes (about434.6GiB). The later Job3243 OPE-only Slurm value158.8GiB is a different workload and must not be used as the k40 eigensolver peak. Neither predicts the exact new peak. The1.5TB allocation must retain a whole-process-tree/cgroup-aware aggregate RSS guard, and any concurrent producer stages must remain within that shared budget.

Use explicit thread/affinity receipts and preserve raw Slurm/process CPU/RSS telemetry. Every background producer must be waited and failures must propagate. Merge only verified new disjoint blocks with identical run metadata, without rewriting vector bytes or producer records. Retain failed attempts rather than silently falling back to old spectra or old postprocess artifacts.

## Current disposition

The initial reuse/recompute constraints are satisfied by the final evidence below. Submission acceptance is recorded in review/release_acceptance.json; no completed new N12 result is asserted.


## Final independent acceptance

PASS for the authorized bounded N12 minimum-k40 submission, subject to the unchanged deployment checksum/package gate and mandatory Linux N6 k40 pipeline inside the allocation before N12 begins. The reviewer made no submission. `review/release_acceptance.json` binds the exact reviewed runtime files and `receipts/smoke_acceptance.json`; it contains no recursive self-hash.

I independently checked all17 smoke runtime SHA pins and9 evidence bindings, every spectrum freeze pin, and reran the main Python verifier plus the unchanged extended verifier on reviewer-owned copies of the actual new N6 exports. Main replay passes27495 checks over all40 selected prefix sources. The extended replay passes48 projected modes,20 raw scalar/tensor rows and8 raw spin2-singlet rows:27 nonvacuum raw ratios, including descendants and unresolved identities. Leading S differs from the fresh mainpost by5.55e-17; T14/stress match exactly at reported precision. Signed full KK reverse error is5.10e-17.

This was an actual ordinary k40 solve at N6,g=.95, not a sign-flip fixture: all seven eigensystem payload SHAs differ from the old k24 run while original basis bytes match. New run SHA is6f020b72ce86ea7ba7d2197c4ec1da55d2e149b3480f613565569dc533c5321c; new L0/L1 saved counts are42/44. Calibration, normalization, edges and Q bind to the new run. The actual attempt to use old-k24 normalization/calibration is rejected. Python replay resolved recorded local path aliases to the same hash-verified workspace files; no producer receipt was rewritten.

The metadata audit independently hashes the eigensystem payloads without deserializing their large V matrices. Its actual N6 total is322 saved states; old-window same-C2 energy differences are at most6.394884621840902e-14. Scalar coverage is33 complete and9 unresolved, with6 covered nonvacuum singlets and1 unresolved. Four metadata rejection tests pass. The review-requested daughter-count fix now uses the same residual-aware padding as its declared lowering guard; final audit source SHA isebea726f1153d91a8938e4465aa359fcbdcb535edd58d5919248db2abdd8d757. This audit is a necessary spectral-window check, not a substitute for the original solver orthogonality/residual gates or operator-based primary evidence.

Deployment retains the accepted two48-core producer processes, waits both, and stops if either fails or exhausts the bounded window retries. Full SHA/index-checked merge preserves new payload bytes and identical new run metadata. Postprocessing uses the measured v005 Xeon build4/BLAS32/action64 policy with the already verified shared implementation, not any N11 candidate code. Storage preflight requires500GiB available, and the job preserves a1350GiB aggregate RSS guard under the1.5TB-class allocation. Exact new peak memory and completion time are not promised.

The principal runtime pins remain spectrum runnerb451780d497d28b4275abc69e26e41aec601fb9ed05a1879cf0341e94dfbe41a; shared candidate47451eaebf2d7aac17566de2712df9743a2aa969c13415fc7b9fa66e2b7ecf50; candidate verifier8902940abbcdcede264a7808afbb6e41b59d91084647f446ca2216a9b00ffad1; physical package673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1. All remaining reviewed runtime/deployment/profile pins are in the release JSON.

No remaining submission blocker. This accepts the calculation and its failure/interpretation gates; it does not assert three excited scalar primaries, full high-spin/current classification, fresh half-current OPE, exact CFT certification or completed N12 results.
