# Validation state

Last updated: 2026-09-14

## Native exact-L Julia 1.11.7 GPU migration

- Status: **pass** for N=6, 7, and 8 full physical calculations under Julia
  1.11.7; twelve formal fresh-process runs across Julia 1.10.12/1.11.7 all
  completed.
- Locked protocol: ordinary O(5) `00p,L=0`, FP64, 16 solve states, eight
  reported states, `ncv=80`, `eig_tol=1e-8`, one Julia thread, one BLAS
  thread, CUDA.jl 5.11.3, KrylovKit 0.10.4, FuzzifiED 1.3.0, CUDA runtime
  12.9, RTX 4070.
- Maximum cross-runtime first-eight energy error is `1.55e-15`; maximum
  GPU/CPU matvec relative error is `3.55e-16`; maximum physical residual is
  `8.72e-9`; maximum orthogonality defect is `1.02e-14`.
- Fresh-process performance favors Julia 1.10.12.  Julia 1.11.7 relative
  total-compute speed is 0.717x/0.715x/0.805x at N=6/7/8.  The N=8
  same-process second solve favors Julia 1.11.7 by 1.167x in eigensolve and
  1.040x in total compute, localizing the fresh-process regression to larger
  first-call compilation overhead.
- Primary N=8 CUDA pool used/reserved high water is 90.19/160 MiB in Julia
  1.10 and 80.22/128 MiB in Julia 1.11.  Device-wide WDDM increments remain
  secondary because of the 4+ GiB desktop baseline and unrelated activity.
- Evidence: `results/julia-runtime-comparison/systematic-20260914T142300000Z/systematic_summary.json`.

## Quick scientific-compute M1

- User entry points: `scripts/run_o5_quick.ps1` and `scripts/o5_quick_compute.jl`.
- Final CUDA result: `results/quick/20260910T032613918Z`; seven real O(5) N=4 sectors, eight published energies per sector, 56 CSV rows, total runtime `24.3368384 s`, maximum independently recomputed relative residual `3.1477430035362073e-9`, and no fallback.
- CUDA solver identity: `fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1`, block size 8, deterministic analytic block, FP64, `maxiter=100`.
- CPU reference identity: `julia-linearalgebra-dense-symmetric-fp64-n4-reference-v1`. The earlier scalar-ARPACK quick candidate was rejected because it missed exact multiplicities in four sectors; the dense replacement restores the complete N=4 spectrum.
- Independent all-sector dense replay agrees with the CUDA first-eight energy lists to at worst `1.3e-14`. A fresh independent CUDA rerun produced 56 rows, maximum residual `3.3253508325681035e-9`, and energies within `1.04e-14` of dense diagonalization.
- Independent verdict: **pass**, confidence `0.99`, with no remaining P0/P1 finding. P2 follow-ups are launcher portability and regression coverage.
- `Nev=8` intersects a continuing degenerate cluster in `00p`, `00m`, `20m`, and `11m`; terminal, CSV, and JSON warnings make this explicit. This is a fixed-count energy list, not a claim that the eighth state closes a full multiplet.

## Quick N=6/N=7 extension and performance comparison

- Final source-bound N=6 correctness output: `results/quick/n6-all-nev8-cuda-final-r4-20260910`; seven sectors, 56 published energies, summed build/solve times `2.8782321/281.0457760 s`, total Julia runtime `293.9923798 s`, maximum relative residual `4.549610193693181e-15`, maximum projected device use `1945.751 MiB`, and no fallback. GPU utilization near 82% was observed during this abnormally slow run, so it is retained for source-bound correctness rather than representative timing.
- N=6 uses the accepted per-sector solve-state schedule: `00m=104`, `11m=32`, and 56 for the other five sectors; effective `ncv` is twice the solve-state request. A smaller 12-state pilot failed to return all requested states, so the accepted oversolve schedule is retained.
- Final source-bound N=7 correctness output: `results/quick/n7-00m-nev8-cuda-final-r4-20260910`; bounded to `00m`, eight published energies from a 128-state solve with `ncv=256`, dimension `39683`, `2926909` nonzeros, build/solve times `3.8933873/240.1319221 s`, total Julia runtime `252.4194891 s`, maximum relative residual `1.8978378275706293e-14`, projected device use `1939.728 MiB`, and no fallback. This run also saw near-82% GPU utilization and is excluded from representative timing.
- Both final runners bind SHA-256 values for the current Julia/PowerShell launchers and `Project.toml`/`Manifest.toml`; Julia selects the larger of wrapper and active-CUDA-UUID-matched `nvidia-smi` samples before applying the fail-closed 7.2 GiB guard.
- CPU comparison host: AMD Ryzen 9 9950X, 16 physical cores and 32 logical processors. Actual CPU benchmark configuration was one Julia thread, `FuzzifiED.NumThreads=1`, and 16 BLAS threads. N=6 historical matching CPU solve medians sum to `17.96 s`; four non-contended/less-contended CUDA trials are `4.45--5.57x` slower (median `4.92x`). The direct N=7 `00m` CPU solve took `12.4614822 s`; five CUDA trials are `4.32--5.07x` slower (median `4.56x`). The final source-bound N=7 run is `4.93x` slower. These are solve-only comparisons, not whole-process or fully parallel CPU scaling claims.
- Current performance conclusion: this workload does not yet amortize CUDA startup, transfers, and iterative-solver overhead. Prioritize a persistent prepared session and phase-level timing; then batch initialization/result transfers and connect resident half-CSC directly to the eigensolver with preallocated device buffers. Do not infer speed from the synthetic half-CSC storage fixture alone.
- Scope: the new N=7 quick output is only an eight-energy `00m` result. The historical accepted 95-state complete prefix remains separate evidence and must not be attributed to this quick run.
- Independent final-r3 review passed before the CPU-wrapper whitelist repair. Final-r4 repeats bind the repaired wrapper; their definitive independent result is recorded after the final re-review. Contended timings have no continuous utilization trace, so their slowdown cannot be assigned to a specific cause.

## Phase 2 contract checkpoint

- Development branch: `codex/phase2-half-csc-cuda`, created from clean handoff HEAD `60cd9af`; `9a92cae` is an ancestor.
- Frozen contract: `docs/ai/phase2-half-csc-contract.md` and `docs/ai/phase2-half-csc-contract.json`.
- Receipt schema: `schemas/phase2_half_csc_poc_receipt.schema.json`.
- Contract/schema v1 review: **pass** after adversarial repairs for raw-metric derivation, exact backend/namespace pairing, exact stage coverage, case-vector cross-products, and per-case matrix/basis identity binding. The v2 amendment additionally restricts successful `P2-F0` to CPU and later stages to CUDA candidates, requires measured positive success timings, and passed final implementation/schema review with no P0/P1 finding.
- This checkpoint contains deterministic negative fixtures and the resident FP64 half-CSC PoC. Formal F0/F1 fixture evidence is now accepted below; no O(5) N=4/N=6 result or performance result has yet been accepted.

## Phase 2 synthetic PoC diagnostic

- Implementation: `scripts/Phase2HalfCSC.jl`; focused test: `test/phase2_runtests.jl`; CUDA fixture smoke: `scripts/validate_phase2_half_csc_fixtures.jl`.
- Focused result: **pass**, 152/152 assertions across exact representation/oracles, deterministic vectors, selector isolation, malformed/overflow rejection, semantic negative controls, and strict receipt validation.
- Bounded RTX 4070 fixture smoke: **pass**, five fixtures × eight vectors × two CUDA candidates = 80 comparisons; maximum matvec relative error `0.0`, maximum Hermiticity bilinear defect `1.4490376169036472e-16`, and maximum three-repeat relative spread `0.0`.
- Independent implementation/contract/schema review: **pass**, high confidence, no P0/P1 finding. The final adversarial repair requires every failed-receipt `provenance.git_status` entry to be a string and has a dedicated rejection test.
- The original smoke remains a `computed_unvalidated` diagnostic. It has now been superseded for fixture-level acceptance by the clean-HEAD formal F0/F1 evidence below. Neither result covers O(5) N=4/N=6 matrices or makes a speed claim.
- Durable diagnosis: `docs/ai/phase2-resident-poc-diagnosis.md`.

## Accepted Phase 2 F0/F1 formal evidence

- Clean evidence HEAD: `83ad653f60fb27175cd99b09962a37f1edd75496` on `codex/phase2-half-csc-cuda`; each accepted wrapper records a clean worktree and the same source-manifest SHA-256 `77e6d12fed07363cc69cac796bdc4707ee22bb019fea3d907244fd96cd5f1b93`.
- Frozen contract SHA-256: `aab94fb9a9edf7d7f40d2a31a883a5929688b2db781d47ce1242644282e8642c`.
- `P2-F0` CPU evidence: `results/phase2-half-csc/20260909T171905108Z-53b6c5a2/phase2_formal_evidence.json`, SHA-256 `2adc1b55e5a37d2b3bf861db3f64d967e064638453f42fffb477974628a7cc2d`; receipt SHA-256 `08128f8fe1b0551cd94ff17742e17ace3b0047206fef38fb0ffef90b040b5342`.
- `P2-F1` upstream full-CSC CUDA evidence: `results/phase2-half-csc/20260909T171803779Z-bef21ba9/phase2_formal_evidence.json`, SHA-256 `41fa2708afe51408c19c19deb26d7783115aeaba57f2680b2bda265269105ea3`; receipt SHA-256 `348dfd51d129e053e6ac6bc70bc70bd7c4f0b33f8fb5a8a9b9af9761ea6a744e`.
- `P2-F1` resident half-CSC CUDA evidence: `results/phase2-half-csc/20260909T171831639Z-d8997b8d/phase2_formal_evidence.json`, SHA-256 `99d69a731f0c9ac4a779d5f74985c06e3b35050f2bb52d4b163ef949a1437354`; receipt SHA-256 `7fd446de8e302a308cee075f329b7a3c08867502c041f6abc355a89c020d2a57`.
- All three wrappers and receipts pass their schemas and semantic verifiers. Independent 120-comparison replay found no metric, output-hash, identity, or storage mismatch. Focused implementation tests pass 152/152 and formal-evidence adversarial tests pass 21/21.
- Maximum matvec relative error is `1.552610484487826e-16`, maximum bilinear defect is `1.4490376169036472e-16`, and maximum repeat spread is `0.0`.
- External telemetry independently recomputes to 4844 MiB over 15/15 PID-bound samples for upstream CUDA and 4860 MiB over 39/39 PID-bound samples for half-CSC CUDA. Both bind to RTX 4070 UUID `65517e0e-91cc-af26-b0a2-5bd65612972f`; GPU telemetry is correctly inapplicable to F0 CPU.
- Independent review: `results/phase2-half-csc/20260909T171905108Z-53b6c5a2/phase2_f0_f1_independent_review.md`, SHA-256 `4dc8a5996db745cac66376fd7196888dc7378fec6fa24b7e0c0218722ff94b01`, verdict **pass**, confidence **high**.
- Raw component artifacts retain `computed_unvalidated`; the immutable independent-review document is the acceptance artifact. Sibling partial/failed harness runs remain preserved but are not accepted evidence.
- Accepted scope is fixture-level P2-F0/P2-F1 correctness and evidence integrity only. It authorizes `P2-N4` execution across all seven frozen O(5) N=4 sectors; it does not assert N4 success or authorize N6, eigensolve/cache publication, streamed tiling, multi-GPU, production, or performance claims.
- Durable formal diagnosis: `docs/ai/phase2-f0-f1-formal-diagnosis.md`.

## Current Phase 1 decision

- Aggregate independent-review verdict: **fail**.
- Harness commit: `4481e5bc4c2dad599e113057f3e2877122f20a84`, clean in every formal run.
- N=4 receipt: `results/phase1/20260908T035831003Z/phase1_receipt.json`, SHA-256 `810D72595791DE522EEF2339B67BC2C9F0B2496ED1F09F1A0354E627AD204E32`, bounded subclaim **pass**.
- N=6 receipt: `results/phase1/20260908T035911373Z/phase1_receipt.json`, SHA-256 `3B8DD572AB793E571BC697752E4A1A3F27453D5C236C205B1E7A05205B6A86BA`, aggregate-blocking **fail** (7/14 sector/mode cases failed).
- N=7 receipt: `results/phase1/20260908T040644723Z/phase1_receipt.json`, SHA-256 `A2378E7DF6EF0A974915BBD2793422F9FFD39EAC0DB0833424C56DCE244D0A0B`, bounded `00m` subclaim **pass** for 95 complete states below the 96-state comparison boundary.
- Independent review: `results/phase1/20260908T040644723Z/phase1_independent_review.md`, SHA-256 `A1141CCC1E203727BC805DA7FB6CBE43F44B24593FB619441AED96DD840C4ADE`.
- Phase 1b BlockLanczos-adapter work is eligible; aggregate Phase 1, N=9/N=10 inference, and production GPU cache publication remain blocked.

All three receipts independently rehash their stdout, stderr, and external `nvidia-smi` telemetry. Peak total device use was 3666 MiB (N=4), 4145 MiB (N=6), and 4895 MiB (N=7), each below 7.2 GiB.

### Phase 1 gate results

| Gate | Result | Decisive evidence |
|---|---|---|
| N=4, all seven sectors | Pass, bounded | Bitwise-equal independent bases and Hamiltonians; every-column FP64 CPU/CUDA `H*x` error `0.0`. This is an operator/matvec result, not an independent dense eigenspectrum result. |
| N=6, all seven sectors × two init modes | Fail | Only 7/14 cases pass. Failures include labelled-projector rank mismatch, refined Gram failure, and complete-prefix rank disagreement. |
| N=7 `00m`, 128-state oversolve | Pass, bounded | States 96--98 form a three-state boundary cluster and are excluded; the remaining complete 95-state labelled subspace passes all thresholds in both modes and three repeats. |

The failure diagnosis and minimum corrective route are recorded in `docs/ai/phase1-upstream-scalar-diagnosis.md`.

## Current Phase 1b decision

- Backend: `fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1`; this is a project-owned adapter, not the unmodified upstream CUDA eigensolver.
- Diagnostic receipt: `results/phase1b/20260908T051930183Z/phase1b_receipt.json`, SHA-256 `BB2232A98512B9491C1F37FF7D23DC9462197F19434F3FC565AF00FC1C2759C8`.
- Independent review: `results/phase1b/20260908T051930183Z/phase1b_independent_review.md`, SHA-256 `0E3E13F2C6B360763D5CB2E1F684A7B3A482DD1A23A301D50595AE01E9832429`, verdict **conditional / fail-closed**.
- Diagnostic verdict: **fail**, correctly fail-closed. Block sizes 3 and 4 are not robust across both initialization modes and the required block-size sensitivity comparison.
- Peak total device use was 4254 MiB, below 7.2 GiB.
- The receipt/component fail-closed gaps identified by the diagnostic review were repaired before the formal p=8 repeat run.

The bounded diagnostic is summarized in `docs/ai/phase1b-pilot-diagnosis.md`.

### Accepted Phase 1b p=8 repeat candidate

- Scope: N=6 `00p` only, block size 8, 48-state published labelled subspace, `analytic` and `default_like` initialization, three independent Julia processes per mode.
- Clean evidence HEAD: `bcb2c657590d76825d2daef2c08f973fcef5e52f` on `codex/local-single-gpu-cuda-phase0`; receipt records `diagnostic_dirty=false` and an empty git-status array.
- Run directory: `results/phase1b-p8-repeats/20260908T095808837Z`.
- Final receipt: `phase1b_p8_repeat_receipt.json`, SHA-256 `1C0CC88C469DD0F46201A8991CF7A7B6D4D7606C6ABA8468C2EBE5D117518536`.
- Aggregate: `phase1b_p8_repeat_aggregate.json`, SHA-256 `D466F92C48CF83DA8994DC7B3A550F0798B62C4B4DB9C8248407E6DF91BEC46E`; six children, 15 pairwise comparisons, zero failures.
- Independent review: `phase1b_p8_repeat_independent_review.md`, SHA-256 `E4068B4E3A8ABBF18CC49781594193C7A8973BFF8A0BBA630ADD4176950B2CFA`, verdict **pass** with no blocking finding.
- All six PIDs are distinct and bind to the same local RTX 4070 UUID. Maximum externally sampled total device use was 4684 MiB (4.57421875 GiB), below the 7372.8 MiB limit.

| Repeat-candidate gate | Independently replayed maximum | Limit | Result |
|---|---:|---:|---|
| Raw H residual, all persisted CPU/GPU raw columns | `9.395790270711152e-9` | `1e-6` | Pass |
| Raw Gram runtime norm | `3.2768523444285543e-12` | `1e-10` | Pass |
| Refined Gram operator norm | `2.2444121738124495e-12` | `1e-10` | Pass |
| Direct CPU/GPU eigenvalue relative error | `7.771561172376096e-16` | `1e-8` | Pass |
| Direct CPU/GPU labelled-projector sine | `4.2146848510894035e-8` | `1e-6` | Pass |
| Fifteen repeat/cross-mode energy spreads | `8.881784197001252e-16` | `1e-10` | Pass |
| Fifteen repeat/cross-mode labelled-projector sines | `4.712160915387242e-8` | `1e-7` | Pass |

Raw component and aggregate statuses remain `computed_unvalidated`; the immutable independent-review document is the acceptance artifact. This acceptance authorizes a contract-first expansion to the remaining N=6 sectors. It does not validate full N=6, full Phase 1/1b, a reusable eigencache, N=9/N=10 inference, or any physical conclusion.

### Accepted full-N=6 Phase 1b evidence

- Formal attempt HEAD: `53360e4bd14f618013ee71e91ada319045a1b78e` on `codex/local-single-gpu-cuda-phase0`.
- Run directory: `results/phase1b-full-n6-repeats/20260908T190019295Z-710370c8`.
- Final receipt SHA-256: `D64755571851D18B6E443A35E99D1504D20BEA874428E3385DBA30CF4E25C763`; verdict **failed**, correctly non-promotable.
- All 42 independent children completed with status `computed_unvalidated`, exit code zero, passing external telemetry, and six persisted binary evidence files. Aggregation then failed because the validator applied `refine_eigensystem!` to the already-refined published payload instead of reconstructing the first refinement from raw evidence.
- The repaired validator derives each complete prefix from persisted oversolve energies, confirms raw/oversolve equality, refines the persisted raw prefix exactly once, and requires the reconstructed values-and-vectors payload SHA-256 to equal the published binary payload before exact report/projector comparison.
- A fresh Julia process replayed the existing evidence through the repaired production helper: 7/7 sectors, 42/42 children, and 105/105 pairwise comparisons passed. This diagnostic cannot promote the old run because source-manifest and Git bindings require a new formal batch under the repaired committed HEAD.
- Independent numerical review: **pass**. Independent fail-closed evidence review: **pass** after correcting the negative fixture to use an explicit oversolve tail and a non-normalization-removable raw-vector mutation.
- Focused raw-prefix replay unit smoke: **pass**. Full-N=6 CUDA stdio/FP64/cuSPARSE/BlockLanczos smoke on the RTX 4070: **pass**.
- The monolithic legacy test process still triggers a native `GPUCompiler` access violation in its earlier 120-dimensional synthetic GPU adapter guard. This occurs before the new full-N=6 replay tests and is recorded as a host/compiler test-infrastructure failure rather than a failed replay assertion.

The required replacement formal batch is now independently accepted:

- Clean evidence HEAD: `c8eda0ed1546febb6920ce9023b15c51c7e6753b` on `codex/local-single-gpu-cuda-phase0`; empty recorded git status.
- Run directory: `results/phase1b-full-n6-repeats/20260909T104508831Z-e4674f31`.
- Final receipt: `phase1b_full_n6_repeat_receipt.json`, SHA-256 `D6820C996B4F473B694A1E2979F081F9241B3AFCC8924E9104F73CF2A03147CD`.
- Top aggregate: `phase1b_full_n6_repeat_aggregate.json`, SHA-256 `939E0B24B132EBBB6E2B43235DDED9045F985C13A13F532CAE3B9383F95223EB`.
- Launcher source manifest SHA-256: `AE26AE9AA9EF73550EDE48F604204EF6436E387744C74F20D434ED6607BB6502`.
- Independent review: `phase1b_full_n6_repeat_independent_review.md`, SHA-256 `2690532D4824BAE2196B15F1BFDBDCA3D431276C76F9D4D6DDEF28615F580933`, verdict **pass** with no blocking finding.
- Exact set: 42 successful child receipts, seven successful sector aggregates, 105 repeat comparisons (42 within-mode and 63 cross-mode), and zero failures.
- All 42 PIDs and invocation UUIDs are distinct and bind to the same local RTX 4070 UUID. Maximum sampled total device use was `6092 MiB`, below the `7372.8 MiB` limit.

| Full-N=6 gate | Independently replayed maximum | Limit | Result |
|---|---:|---:|---|
| Raw H residual | `9.816514099154676e-9` | `1e-6` | Pass |
| Raw Gram norm | `7.741560495537334e-12` | `1e-10` | Pass |
| Refined H residual | `3.6756270011385847e-9` | `1e-6` | Pass |
| Refined L² residual | `5.966113367531301e-7` | `1e-6` | Pass |
| Refined C₂ residual | `5.99115153556213e-7` | `1e-6` | Pass |
| Refined Gram operator norm | `2.5289794758977108e-12` | `1e-10` | Pass |
| Direct CPU/GPU eigenvalue relative error | `8.881784197001252e-16` | `1e-8` | Pass |
| Direct CPU/GPU labelled-projector sine | `4.712160915387242e-8` | `1e-6` | Pass |
| 105 repeat/cross-mode energy spreads | `9.992007221626409e-16` | `1e-10` | Pass |
| 105 repeat/cross-mode labelled-projector sines | `5.3726900748371916e-8` | `1e-7` | Pass |

The raw artifacts remain `computed_unvalidated`; the immutable independent-review document is the acceptance artifact. The claim is limited to all seven frozen N=6 sectors under the project-owned FP64 CUDA/cuSPARSE BlockLanczos adapter. It does not validate the unmodified upstream eigensolver, N>6 or N=9/N=10 inference, production eigencache publication, multi-GPU execution, or broader physical claims. This bounded acceptance makes a contract-first Phase 2 local matvec proof-of-concept eligible.

## Accepted checkpoint

- Run directory: `results/20260907T164354424Z`
- Aggregate receipt: `results/20260907T164354424Z/phase0_receipt.json`
- Receipt SHA-256: `8C931C7D8DFE398F95A8B2710731F9961F5C284B26AEB2360E3B4DF631D2C56A`
- Independent review: `results/20260907T164354424Z/phase0_independent_review.md`
- Review verdict: `pass`
- Accepted claim tier: `numerically_validated` for Phase 0 only
- Phase 1 decision: eligible

Raw component JSON files intentionally retain their pre-review `computed_unvalidated` status. The independent review is the immutable acceptance artifact; raw evidence was not rewritten after review.

## Gate results

| Gate | Result | Decisive evidence |
|---|---|---|
| 0A | Pass | `CUDA.functional() == true`; required FuzzifiED extensions loaded; FP64 smoke result 32.0; peak total device use 3480 MiB |
| 0B | Pass | Unmodified upstream `GetEigensystemCuda`, official `nm=12`, all eight sectors, at least 20 finite eigenpairs per sector; peak 3634 MiB |
| 0C | Pass | Independent CPU/GPU/dense Hamiltonians; both initialization modes and all repeats pass; peak 3506 MiB |

The default device-memory limit was 7372.8 MiB (7.2 GiB) for every gate.

## Gate 0C maxima

| Metric | Observed | Required limit |
|---|---:|---:|
| GPU residual | `3.781234232103008e-9` | mode-specific `max(10*CPU, 1e-8)` |
| GPU orthogonality defect | `1.4481525505533473e-14` | `1e-10` |
| GPU/dense eigenvalue relative error | `2.1490299403154205e-14` | `1e-8` |
| GPU/dense complete-cluster principal sine | `1.4901161193847656e-8` | `1e-6` |
| CPU/GPU complete-cluster principal sine | `3.650024149988857e-8` | `1e-6` |
| Three-repeat eigenvalue spread | `9.059419880941277e-14` | `1e-10` |
| Three-repeat projector sine | `2.1073424255447017e-8` | `1e-7` |

## Known nonblocking gaps

- Gate 0B JSON does not duplicate `tol=1e-8` and `finite_vectors=true` as standalone fields; both checks are present in the frozen, hashed script.
- The accepted run predates the first repository commit and therefore records an unborn HEAD/untracked worktree. Its decisive inputs and logs are nevertheless content-addressed. Future accepted runs should record a committed HEAD.

## Promotion rule

Do not promote aggregate O(5) outputs above `computed_unvalidated` until Phase 1 independently demonstrates N=4/N=6 and N=7 spectrum, residual, orthogonality, and complete-subspace agreement under the plan's tolerances and memory policy. The accepted N=6 `00p` p=8 repeat candidate is a bounded subclaim and does not satisfy this aggregate promotion rule by itself.
