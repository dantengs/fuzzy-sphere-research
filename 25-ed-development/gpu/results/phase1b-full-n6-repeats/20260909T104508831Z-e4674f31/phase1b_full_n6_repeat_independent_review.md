# Phase 1b full-N=6 clean-repeat independent evidence review

## Verdict

**PASS** — no blocking finding.

This verdict is limited to the persisted clean-HEAD evidence for the project-owned N=6 FP64 CUDA/cuSPARSE BlockLanczos adapter: all seven frozen sectors, two initialization modes, three independent Julia processes per mode, and the complete labelled subspaces selected by the frozen cutoff contract. The review did not rerun an eigensolve.

Review root:

`C:\\Users\\researcher\\Documents\\ChatGPT\\fuzzy sphere × GPU\\results\\phase1b-full-n6-repeats\\20260909T104508831Z-e4674f31`

The source, contracts, schemas, logs, JSON, and binary evidence were reviewed read-only. The raw machine artifacts intentionally retain status `computed_unvalidated`; this immutable review document records the independent acceptance decision.

## Frozen provenance and artifact hashes

| Item | Independently verified value | Result |
|---|---|---|
| Git HEAD | `c8eda0ed1546febb6920ce9023b15c51c7e6753b` | clean and equal across receipt, aggregates, children, and source manifest |
| Branch | `codex/local-single-gpu-cuda-phase0` | exact match |
| Final receipt | SHA-256 `d6820c996b4f473b694a1e2979f081f9241b3afcc8924e9104f73cf2a03147cd` | parsed, schema-valid, and accepted by the official validator |
| Top aggregate | SHA-256 `939e0b24b132ebbb6e2b43235dded9045f985c13a13f532cae3b9383f95223eb` | exact receipt binding; zero failures |
| Launcher source manifest | SHA-256 `ae26ae9aa9ef73550ede48f604204ef6436e387744c74f20d434ed6607bb6502` | all 28 entries exist and rehash to their claims |
| Full-N=6 contract | SHA-256 `e32c60170194c9c490398b2d31ba155b15c2f31a04c010e668548b3e190744b7` | exact throughout the evidence graph |
| Phase 1 O(5) contract | SHA-256 `fc1c6e6cda1ce2bb6138eda8c2fc4fae971bdfcd3d3e13826e576e720c241c9d` | exact throughout the evidence graph |

The final receipt validator was independently rerun against the frozen source-manifest and Git environment and returned `FULLN6_FINAL_RECEIPT_REVALIDATION_PASS`.

## Exact evidence set and integrity

- 42/42 child receipts succeeded: seven sectors × two initialization modes × three independent processes.
- 7/7 sector aggregates succeeded.
- 105/105 GPU repeat comparisons are present: 42 within-mode and 63 cross-mode.
- All failure arrays are empty.
- 93/93 formal JSON artifacts pass their schemas.
- All 252 numerical evidence-file SHA-256 values were recomputed. Receipt-to-component, telemetry, log, binary, sector, top-aggregate, and final-receipt bindings all match.
- No cache evidence was used; all 42 components declare the frozen no-cache policy.
- A read-only replay rebuilt all seven sector operators and repeated raw-prefix first refinement, complete report/projector checks, and all 105 pairwise comparisons. All 42 children and all seven sectors passed without calling an eigensolver.

## Independent numerical replay

| Gate | Maximum observed | Frozen limit | Result |
|---|---:|---:|---|
| Raw relative H residual | `9.816514099154676e-9` | `1e-6` | pass |
| Raw Gram norm | `7.741560495537334e-12` | `1e-10` | pass |
| Refined H residual | `3.6756270011385847e-9` | `1e-6` | pass |
| Refined L² residual | `5.966113367531301e-7` | `1e-6` | pass |
| Refined C₂ residual | `5.99115153556213e-7` | `1e-6` | pass |
| Refined Gram operator norm | `2.5289794758977108e-12` | `1e-10` | pass |
| Direct CPU/GPU eigenvalue relative error | `8.881784197001252e-16` | `1e-8` | pass |
| Direct CPU/GPU labelled-projector sine | `4.712160915387242e-8` | `1e-6` | pass |
| Pairwise GPU eigenvalue spread | `9.992007221626409e-16` | `1e-10` | pass |
| Pairwise labelled-projector sine | `5.3726900748371916e-8` | `1e-7` | pass |

The strictest normalized numerical gates are the refined C₂ residual at about 59.91% of its limit, the refined L² residual at about 59.66%, and the repeat labelled-projector sine at about 53.73%. The dynamic GPU residual gate also passes for all 42 children; its largest observed-to-limit ratio is about 0.3111.

## Sector completeness and cutoff replay

The cutoff decision was independently reconstructed from all 84 CPU/GPU oversolve payloads.

| Sector | Children | Published states | Cutoff action | Maximum direct eigenvalue error | Maximum direct projector sine |
|---|---:|---:|---|---:|---:|
| `00p` | 6 | 48 | retained closed boundary, states 44–48 | `6.661338147750939e-16` | `3.942476676500724e-8` |
| `00m` | 6 | 96 | retained closed boundary, states 95–96 | `8.881784197001252e-16` | `3.942476676500724e-8` |
| `10p` | 6 | 48 | retained closed boundary, states 47–48 | `7.216449660063518e-16` | `4.2146848510894035e-8` |
| `10m` | 6 | 46 | excluded straddling cluster, states 47–49 | `6.661338147750939e-16` | `3.942476676500724e-8` |
| `20p` | 6 | 46 | excluded straddling cluster, states 47–49 | `6.661338147750939e-16` | `3.650024149988857e-8` |
| `20m` | 6 | 46 | excluded straddling cluster, states 47–49 | `6.661338147750939e-16` | `3.650024149988857e-8` |
| `11m` | 6 | 24 | retained closed boundary, state 24 | `6.661338147750939e-16` | `4.712160915387242e-8` |

Every published payload was reconstructed from persisted pre-refinement raw evidence and matched its published values-and-vectors payload SHA-256 exactly. This closes the earlier double-refinement evidence gap.

## Process and GPU telemetry evidence

- All 42 PIDs and invocation UUIDs are distinct.
- Every child binds to the same local NVIDIA GeForce RTX 4070 UUID: `65517e0e-91cc-af26-b0a2-5bd65612972f`.
- All 42 external telemetry records pass. Each contains at least 96 samples in which the target PID is present.
- Maximum prelaunch total device use: `6005 MiB`.
- Maximum sampled total device use: `6092 MiB`, below the `7372.8 MiB` limit, leaving `1280.8 MiB` of contractual headroom.
- Maximum conservative projected use: about `6.129 GiB`, below the `7.2 GiB` limit.

The longest observed GPU eigensolve was `41.2991113 s`; total GPU eigensolve time across the 42 children was `1246.6339997 s`. These timings are descriptive and are not a production-performance claim.

## Validation notes

- The focused raw-prefix replay unit smoke passed.
- The official CUDA stdio/FP64 kernel/cuSPARSE/BlockLanczos smoke passed on the RTX 4070.
- The source test file parses successfully.
- The monolithic legacy test process still reaches a native `GPUCompiler` access violation in an earlier 120-dimensional synthetic GPU adapter guard, before the new full-N=6 replay tests. This is recorded as a host/compiler test-infrastructure failure, not as a passed full-suite run and not as a failed full-N=6 assertion.

## Findings and claim boundary

Blocking findings: **none**.

This review accepts only the persisted numerical and provenance claim at clean HEAD `c8eda0ed1546febb6920ce9023b15c51c7e6753b`: one local RTX 4070, N=6, all seven frozen sectors, two initialization modes, three independent Julia processes per mode, and the specified complete labelled subspaces under the project-owned FP64 CUDA/cuSPARSE BlockLanczos adapter.

It does not validate the unmodified upstream FuzzifiED eigensolver, N>6 or N=9/N=10 inference, a production eigencache, multi-GPU execution, external trusted timestamping/signature, production performance, or a broader physical/continuum conclusion. Aggregate Phase 1 remains historically failed for the unmodified upstream scalar-CUDA route; this accepted Phase 1b result authorizes only the next contract-first local single-GPU development step.
