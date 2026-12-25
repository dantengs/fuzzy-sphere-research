# Independent review: zhou_v0.0.4 N10 Locked coupling pilot

2026-10-03. Reviewer scope is the new N10 task and its isolated staging/branch. Existing N12 jobs and artifacts are outside the mutation scope. This reviewer owns only this report and `reviewer_*` scripts; implementation and submission are owned separately.

## Physical condition and initial evidence

The signed objective is `F(g)=2(ET−E0)/(EJ−E0)−3`. The current gap fixes the scale; no stress-based rescaling is permitted. The anchor roles remain the lowest-energy C2=0 state in (0,0),L0, C2=3 in (0,1),L1, and C2=0 in (0,0),L2. These are finite-size gap-matching candidates, not a proof of a critical CFT or global ground state among every sector.

Independent parsing of `receipts/source_n10_spectrum.tsv` (SHA256 `20a0d3e371fc8048e84f83320092493cd3d269e53c139f2175158f2f5847f26f`) gives, at g=0.9437:

| Anchor | Energy |
|---|---:|
| E0 | 13.317396353877919 |
| EJ | 16.565310379798550 |
| ET | 18.189263577010150 |

Hence F=−2.349661158973504e−6, already inside the proposed 1e−5 objective tolerance. Starting with g0±4.9e−5 to close a local bracket is appropriate. Returning the unchanged g0 after bracket, continuity and ordinary-solver verification is a legitimate outcome; the controller should not move g merely to produce a different number.

## Controller review

The updated controller preserves the previously reviewed original-A absolute H residual gate ≤1e−7 over every returned state, orthogonality Frobenius gate ≤1e−7, returned/requested/reported-converged counts, absolute anchor C2 residual ≤1e−6, integer-C2 resolution of every state below the selected anchor, and a closed terminal window. A fixed-seed full-block random starting vector prevents an exact-C2 warm start from hiding lower states in other symmetry sectors.

Static inspection confirms N10 uses bounds [0.85,1.08], at most 16 distinct couplings, a bidirectional bracket search, valid exact-zero endpoints, and both |F|≤1e−5 and bracket width≤1e−4 before success. Final selection remains inside the final bracket. The final state overlaps use the nearest *distinct* evaluated coupling, with all three ≥0.95, and a fresh ordinary-Lanczos solve checks energies and same-g overlaps. Unbracketed or exhausted searches remain failure receipts with usable point checkpoints preserved.

Source identity binds the saved basis/run, anchor receipt, controller, physical module/helper files, loaded physical package, full KrylovKit tree, repair SHA `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`, performance helper, and immutable selected-thread settings. Production H/C actions and residual checks pass the chosen per-block worker count explicitly. Action tuning occurs after setting g=0.9437; the nn+dd construction template is not used as the physical benchmark Hamiltonian.

No new scientific root-control blocker was found. The final reviewed controller SHA256 is `a9b78004630bda758afb6aa85222eaae55eef7881b994280621c1c0b7a603bde`; the performance helper SHA256 is `29acc8dc1757796c3f81ebd85f39836bdee96112158f3de275b05e52609ef6b5`.

## Performance acceptance contract

The prior Job3065 evidence passed all 16 N6/N10 solver cases, but repaired Locked was approximately 1.33–1.52 times slower in those comparisons. This experiment must not advertise an established speedup or a goal of 100% CPU utilization. Thread selection optimizes the measured time of a documented workload; higher busy-core counts can accompany worse elapsed time.

Required benchmark receipts must include actual basis/input/operator identity, all warmed forward/reverse samples, full-vector or full-matrix output error checks, and the exact median aggregation/weights used for selection. Choose the fewest threads within 5% of the fastest measured score, and record both the selected and fastest result. Per-block H/C weighting is a workload assumption and must be explicit; one common selection need not individually minimize both H and C times.

The construction probe uses the actual largest available segment-basis matrix but caps retained columns at 64. This is a bounded representative kernel test, not proof of optimal threads for every complete BuildSegOperator stage. Record original matrix dimensions, selected column count, sector/group, and operator harmonic. Full-stage timing of the actual scan should be reported separately from probe speedups.

The controller records eigensolver H callback calls and wall time separately from original-H/C validation actions. Report actual callback count against solver numops, and interpret eigensolver non-callback time as including orthogonalization and other solver/measurement overhead. CPU percentages use the actual 256-physical-core allocation denominator, rather than changing the denominator to make utilization appear larger.

## Final review disposition

**PASS for committing and submitting the isolated, guarded N10 experiment**, using the exact controller/helper SHAs above. This is not a certification of a completed N10 tuning result.

The final helper was inspected for warmed settings, forward/reverse samples, full output checks, precise score formulas, CPU-clock behavior, and requested-worker versus exclusive-core denominators. An apparent stage-worker labeling issue in an earlier snapshot was already fixed in the final controller: `solve_target` sets `FuzzifiED.NumThreads=block.workers`, so stage defaults match the explicit action workers. The submit script exports `TUNING_EXCLUSIVE_PHYSICAL_CORES=256`; the physical-affinity launcher independently requires 256 distinct (package,core) pairs. The release gate checks all 16 prior N6/N10 solver cases and the repair SHA, without importing any N12 thread choice. N6 regression precedes N10 inside the job.

The actual final N6 smoke is `results/smoke_n6_final`, with `receipts/smoke_n6_final.log`; the earlier `smoke_n6` output is not the acceptance artifact because its helper changed during that run. Independent `code/reviewer_audit.py` replay produced `receipts/reviewer_smoke_n6_final.json` with **745 checks passing**:

- Three point receipts contain nine anchor evaluations: initial Locked and ordinary, followed by a distinct-g Locked solve.
- All 60 construction/action benchmark samples pass the full-output accuracy test; the maximum recorded scaled error is zero in this small smoke.
- Every median and the fewest-within-5% selection was independently recomputed. The local four-thread smoke selected native build 1, BLAS 4, and action workers ground/current/stress=4/2/4. These are smoke-machine choices, not production EPYC selections.
- Maximum recorded absolute original-H residual is `4.296873430861367e-10`, anchor C2 residual `6.888163072522726e-13`, and orthogonality Frobenius error `1.1998530630900139e-13`. Recomputing F from the saved three energies gives zero discrepancy.
- Per-action stage labels match actual 4/2/4 workers and BLAS1. H callback counts equal solver numops, and callback/noncallback timing arithmetic passes.

The separate `code/tuning_root_test.jl` extracts the actual production root-loop text and exercises exact-initial, nearby, left-root, right-root, and unbracketed scalar oracles. `receipts/tuning_root_test.log` records all passes; the successful cases use 2, 3, 6, and 9 distinct points and meet bounds, F and width conditions. These tests cover the production loop that smoke mode deliberately does not enter.

The independent audit replays recorded residuals/overlaps and raw benchmark samples; it does not claim a separate large H/eigenvector calculation. Actual N10 action accuracy, selected threads, initial/final ordinary checks, root/continuity receipt, and full-stage resource costs remain acceptance conditions of the submitted experiment. The 330 GiB guard is protection, not a measured peak or promised bound. Nested `prepare_all` and constituent stage times are inclusive and should not be summed as disjoint costs.

No job was submitted or changed by this reviewer. No N10 whole-pipeline speedup is certified by this report, and unchanged implementation SHAs do not need another N6 rerun solely for this review.
