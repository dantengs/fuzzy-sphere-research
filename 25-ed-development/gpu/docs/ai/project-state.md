# Project state

Last updated: 2026-09-14

## Current checkpoint

- Julia 1.11.7 now completes the native exact-L O(5) CUDA path for N=6, 7,
  and 8 on branch `codex/exact-l-julia111-gpu-benchmark`.  A narrow Windows
  compilecache transport workaround and isolated pinned environment remove
  the former `pipe_open EBADF` startup failure without changing the physical
  operator or numerical package versions.
- The formal two-runtime batch contains two fresh-process runs per N and
  runtime, with reversed second-pass order.  Julia 1.11.7 runs at
  0.717x/0.715x/0.805x the Julia 1.10.12 total-compute speed for N=6/7/8,
  but the N=8 paired warm profile reverses the result: warmed eigensolve and
  total compute are 1.167x and 1.040x faster.  The difference is a 5.552 s
  larger first-call GPU/Krylov compilation cost in Julia 1.11.
- N=8 process-owned CUDA pool use changes from 90.19 MiB in Julia 1.10 to
  80.22 MiB in Julia 1.11; reserved high water changes from 160 to 128 MiB.
  Cross-runtime energies agree within `1.55e-15`, maximum matvec error is
  `3.55e-16`, and maximum residual is `8.72e-9`.  Formal evidence is under
  `results/julia-runtime-comparison/systematic-20260914T142300000Z/`.
- The quick scientific-compute path now supports real O(5) N=4 and N=6 calculations across all seven frozen sectors, plus the bounded N=7 `00m` sector, and writes `spectrum.csv`, `summary.json`, preflight/baseline data, raw logs, and a source-hashed `runner.json`. N=6 uses the accepted FP64 block-size-8 KrylovKit BlockLanczos adapter over CUDA/cuSPARSE; N=7 keeps the accepted 128-state upstream scalar-CUDA route. N>4 CPU execution remains a reference benchmark rather than a user-facing quick backend.
- The verified CUDA run `results/quick/20260910T032613918Z` produced 56 rows (seven sectors times eight states), all finite, ascending, and converged, with maximum relative residual `3.1477430035362073e-9`, total runtime `24.3368384 s`, and no backend fallback. Independent dense diagonalization agrees sector-by-sector to at worst `1.3e-14`; an independent fresh CUDA rerun also passed.
- The final source-bound N=6 correctness run `results/quick/n6-all-nev8-cuda-final-r4-20260910` produced 56 rows across all seven sectors, maximum relative residual `4.549610193693181e-15`, maximum projected device use `1945.751 MiB`, and no fallback. Its summed CUDA solve time was an anomalous `281.0457760 s`; concurrent GPU utilization near 82% was observed, so this run is not used as a representative performance point. Four earlier successful trials with the same numerical route span `79.94--100.10 s`, median `88.43 s`; against matching CPU solve medians totaling `17.96 s`, CUDA is `4.45--5.57x` slower, median `4.92x`.
- The final source-bound N=7 correctness run `results/quick/n7-00m-nev8-cuda-final-r4-20260910` is intentionally limited to `00m`. It produced eight rows, maximum relative residual `1.8978378275706293e-14`, projected device use `1939.728 MiB`, and no fallback. Its `240.1319221 s` solve was likewise recorded under near-82% GPU utilization and excluded from representative timing. A direct same-host CPU reference solved the same `39683`-dimensional, `2926909`-nonzero, 128-state/`ncv=256` problem in `12.4614822 s`. Across five earlier successful CUDA trials the solve range is `53.83--63.20 s`, median `56.77 s` (`4.32--5.07x`, median `4.56x` slower).
- The comparison host uses an AMD Ryzen 9 9950X (16 physical cores, 32 logical processors). The measured FuzzifiED sparse build/CPU solver path ran with one Julia thread and `FuzzifiED.NumThreads=1`; BLAS reported 16 threads. These figures therefore are not a fully parallel 16-core CPU scaling result.
- Final independent review passed the pre-wrapper-fix numerical route with no P0/P1; final-r4 re-review is recorded in `docs/ai/validation-state.md`. Contended final timings lack continuous utilization telemetry and must not be used for bottleneck attribution.
- Fixed `Nev=8` cuts a continuing degenerate cluster in `00p`, `00m`, `20m`, and `11m`. The quick command warns in the terminal and records `cutoff_cluster_continues=true` in CSV and JSON; it intentionally emits exactly the requested eight rows and does not claim a complete boundary multiplet.
- Effective 2026-09-10, the highest development priority is scientific-compute-first: a one-command real O(5) calculation and human-readable result must precede any further receipt/schema/telemetry expansion. The controlling execution plan is `docs/ai/rapid-scientific-compute-first-plan.md`.
- Phase 2 development now continues on `codex/phase2-half-csc-cuda` from handoff commit `60cd9af`; `9a92cae` is in its history.
- The Phase 2A/2B resident half-CSC v2 contract, machine receipt schema, deterministic fixture matrix, exact stage coverage, mixed-index semantics, and fail-closed backend/provenance gates are frozen in `docs/ai/phase2-half-csc-contract.{md,json}` and `schemas/phase2_half_csc_poc_receipt.schema.json`.
- Clean-HEAD formal `P2-F0` CPU, `P2-F1` upstream full-CSC CUDA, and `P2-F1` resident half-CSC CUDA evidence at `83ad653f60fb27175cd99b09962a37f1edd75496` has passed schema validation, semantic replay, independent numerical replay, SHA/provenance audit, and external PID-bound telemetry review. The independent verdict is **pass**, high confidence, with no disagreement or minimum fix.
- Across the accepted F0/F1 evidence, maximum matvec relative error is `1.552610484487826e-16`, maximum Hermiticity bilinear defect is `1.4490376169036472e-16`, and repeat spread is zero. Upstream and half-CSC peak sampled device use is 4844 MiB and 4860 MiB, respectively, with every accepted sample bound to the child PID and the same RTX 4070 UUID.
- Accepted Phase 0/1/1b evidence remains on historical branch `codex/local-single-gpu-cuda-phase0`.
- Phase 0 is complete and independently reviewed as **pass**.
- Phase 1 aggregate verdict remains **fail** for the unmodified upstream scalar-CUDA route: it passes N=4 and the bounded N=7 `00m` subclaim, but N=6 passes only 7 of 14 sector/mode cases.
- The clean-HEAD Phase 1b block-size-8 repeat candidate for N=6 `00p` is independently reviewed as **pass**: both initialization modes and all three independent processes per mode pass the frozen raw/refined, complete-boundary, labelled-projector, repeatability, provenance, and memory gates.
- The first full-N=6 formal attempt at HEAD `53360e4bd14f618013ee71e91ada319045a1b78e` completed all 42 CPU/GPU children and persisted all six binary evidence payloads per child, but failed closed during sector aggregation because the validator incorrectly refined already-refined published states a second time.
- The replay repair rebuilds the canonical published eigensystem from the persisted pre-refinement raw prefix and requires an exact published payload hash match before comparing the full refinement report and labelled projectors.
- The repaired clean-HEAD full-N=6 formal run at `c8eda0ed1546febb6920ce9023b15c51c7e6753b` is independently reviewed as **pass**: 42/42 children, 7/7 sector aggregates, and 105/105 repeat comparisons pass with zero failures. The final receipt and top aggregate SHA-256 values are `d6820c996b4f473b694a1e2979f081f9241b3afcc8924e9104f73cf2a03147cd` and `939e0b24b132ebbb6e2b43235dded9045f985c13a13f532cae3b9383f95223eb`.
- Validated subclaims now include the N=4 O(5) operator/matvec slice, the N=7 `00m` 128-state oversolve with a complete 95-state prefix below the 96-state comparison boundary, and all seven frozen N=6 sectors under the project-owned Phase 1b FP64 CUDA/cuSPARSE BlockLanczos adapter.
- The historical N=6 upstream failures are consistent with the documented inability of a single-vector Krylov method to recover repeated eigenspaces reliably; the accepted Phase 1b adapter result does not retroactively validate that unmodified upstream route.
- No N=9/N=10 inference, production GPU eigencache, streamed tiling, or multi-GPU implementation is authorized by this checkpoint. The accepted custom kernel result is a bounded correctness result and carries no production or performance claim.
- The authoritative development plan is `O5_LOCAL_SINGLE_GPU_CUDA_DEVELOPMENT_PLAN_20260907.md`.

## Implemented Phase 0 scope

- Isolated Julia 1.10.12 environment and project-local depot workflow.
- Exact package pins: CUDA.jl 5.11.3, FuzzifiED 1.3.0, and KrylovKit 0.10.4.
- CUDA environment and extension smoke gate (0A).
- Unmodified upstream eight-sector Ising CUDA example gate at `nm=12` (0B).
- Independent CPU/GPU/dense FP64 comparison with explicit and default `initvec`, three GPU repeats per mode (0C).
- Fail-closed 7.2 GiB default device-memory guard and external `nvidia-smi` telemetry.
- Content-addressed run receipt, raw logs, and an independent review artifact.

## Next authorized development step

First remove repeated setup costs from the measured quick path: introduce a persistent prepared-operator/session API and record separate startup/JIT, Hamiltonian build, CSC materialization, host-to-device, Krylov, device-to-host, residual, and cleanup timings. Then integrate resident half-CSC as a solver-facing device-vector-in/device-vector-out operator with preallocated buffers and compare it against full-CSC CUDA. Preserve the accepted N=6 per-sector solve-state schedule and the N=7 `00m` boundary; the failed 12-state N=6 pilot is evidence that oversolve must not be reduced without degeneracy/projector gates.

## Scope boundaries

- Phase 0 does not physically validate the O(5) model.
- Aggregate Phase 1 is not accepted; successful bounded subclaims do not validate all O(5) sectors or production performance.
- The accepted full-N=6 Phase 1b evidence covers all seven frozen N=6 sectors under the project-owned adapter; it does not validate N>6, the unmodified upstream eigensolver, or production use.
- The new quick N=7 result covers only the first eight energies of `00m`; it is not a new 95-state result and says nothing about other N=7 sectors.
- The N=7 result validates 95 complete states, not 96 isolated states; states 96--98 form the excluded boundary cluster.
- Multi-GPU execution remains future work.
- CUDA debug metadata is disabled with Julia `-g0` because CUDA 12.9 `ptxas` rejects the workspace's non-ASCII path in PTX line metadata; FP64 computation is unchanged.
