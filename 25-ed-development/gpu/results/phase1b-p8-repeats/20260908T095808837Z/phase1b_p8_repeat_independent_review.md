# Phase 1b p=8 clean-repeat independent evidence review

## Verdict

**PASS** — no blocking finding.

This verdict is strictly limited to the clean-HEAD **N=6 `00p`, block-size-8 repeat candidate** defined by `phase1b-p8-repeat-contract-v1`: two initialization modes (`analytic`, `default_like`), three independent Julia processes per mode, and the persisted 48-state labelled subspaces. It does **not** assert that full N=6, full Phase 1, or full Phase 1b has passed.

Review root:

`C:\Users\researcher\Documents\ChatGPT\fuzzy sphere × GPU\results\phase1b-p8-repeats\20260908T095808837Z`

The review was read-only with respect to source, contracts, schemas, logs, JSON, and binary evidence. I did not call `eigsolve` or rerun an eigensolve. I independently rebuilt the frozen H/L²/C₂ operators and replayed the persisted binary payloads through the project readers and numerical gates.

## Frozen provenance and top-level bindings

| Item | Independently observed value | Result |
|---|---|---|
| Git HEAD | `bcb2c657590d76825d2daef2c08f973fcef5e52f` | matches receipt and current checkout |
| Branch | `codex/local-single-gpu-cuda-phase0` | matches receipt and current checkout |
| Receipt run status | `computed_unvalidated`, `diagnostic_dirty=false`, `git_status=[]` | clean acceptance attempt |
| Final receipt | `phase1b_p8_repeat_receipt.json`, SHA-256 `1c0cc88c469dd0f46201a8991cf7a7b6d4d7606c6aba8468c2ebe5d117518536` | parsed and schema-accepted |
| Aggregate | `phase1b_p8_repeat_aggregate.json`, SHA-256 `d466f92c48cf83da8994dc7b3a550f0798b62c4b4db9c8248407e6df91bec46e` | equals final-receipt claim; exit code 0 |
| Repeat contract | `docs/ai/phase1b-p8-repeat-contract.json`, SHA-256 `13cab1446a121068aa13ffe660a50034422bb29227876ecaddf0abac2e01b0c0` | equals receipt, child, binary, and current contract binding |
| Backend | `fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1` | exact in contract/receipt/aggregate/children/binaries |
| Namespace | `phase1b/o5-vector-highest-weight-v1/blocklanczos-cusparse-fp64-v1/repeats-v1` | exact in contract/receipt/aggregate/children/binaries |
| Rebuilt matrix | dimension `4450`, nnz `199928`, SHA-256 `e810d916bf12e11f5f08cfb7e003135389aac9320266b477a324d8ccb78a6462` | equals aggregate, all children, and all binary identities |
| Runtime source manifest | `runtime_source_manifest.json`, SHA-256 `17a1b3f0fd9d8447dbb611bbf16d42c8ec1845aeb01bd5e0f758107fbc93695f` | 15 runtime entries; identical in all six child components |
| Final source manifest | 23 unique entries in `source_paths` | every path exists and every SHA-256 matches current bytes |

`require_phase1b_repeat_contract()` accepted the contract and its eight immutable dependency/configuration hashes. The 15-entry runtime manifest matches the corresponding entries in the final 23-entry manifest, and all six child `environment.source_sha256` objects match it exactly. The pre-review worktree was clean at the recorded HEAD; the result directory is ignored evidence storage, so this review file does not alter tracked-source cleanliness.

## Receipt-to-file SHA-256 chain and process/telemetry evidence

Every final-receipt child object equals its standalone child receipt. Every final child-receipt binding, aggregate child binding, component claim, telemetry claim, stdout/stderr claim, and six-file evidence claim was recomputed from bytes and matched.

Paths in this table are relative to the review root. Each child directory additionally contains the six verified binaries `cpu_published.o5p8`, `gpu_published.o5p8`, `cpu_raw.o5p8`, `gpu_raw.o5p8`, `cpu_oversolve.o5p8`, and `gpu_oversolve.o5p8`.

| Child | `child_receipt.json` SHA-256 | `phase1b_p8_repeat_child.json` SHA-256 | `external_gpu_telemetry.json` SHA-256 | PID | samples / target-present | peak MiB |
|---|---|---|---|---:|---:|---:|
| `analytic-1/` | `6a994ab3667fd89dc7f80d767ece355c9990b00c713cacd4a3a1db693aacc686` | `a6f7da66335d57322a46953615800d238b1c6b9229117ea1eca2b03dfa032443` | `b6767098ab9ef67c5ef3979c541004975d6ca202bff2e57c0738fe49afd0e52d` | 94640 | 136 / 89 | 4531 |
| `analytic-2/` | `ba22510233fc3e3cb22fd3e491c7fe6a4bcf9be32da48d9f4cf9127f5d261fa1` | `6bc8b7aa8e19760ce360e36701e83eeebca127a38fdf0a7cdc3f22b4b26a1220` | `9082207900d934fe4597bd5269616d4a46db54cddbeab8425a2120aa1c25d70a` | 90080 | 136 / 89 | 4524 |
| `analytic-3/` | `e844d0824abb8d26fc542ec6b42e9449dd8bb409945c769a51631bd84e1578f6` | `b0486272f7f21803c07498f78d813d88cb317229277a57c02086ac11c42c1a25` | `80322ab9aec1796bad7a1e7b284c157a7c96916f4df2c9e7a469d4933cea7151` | 96476 | 137 / 90 | 4492 |
| `default_like-1/` | `b460d48056c72bdbf1ba482a32eddc835a6fb091429ec823181631263f2432cd` | `5c84fdd228c1e18d274824802f513913cb5b599a45db327e1cf49860fdf5c50a` | `f4080e5dd6ab291d621f57eae20dfbd3405bae0cb11eb26d320fc57f1e002390` | 94220 | 135 / 88 | 4684 |
| `default_like-2/` | `9722de764cbb3909e7f91e9dc02d4443c3189f0d37060d0028d8275ecae3c58b` | `2c3e671a842287dc28f59b2b2500d1988a4ce9b6eb6fbcb257a292d8a6ce786d` | `b43daadd1605a42f6048151987db143d6fdbb2701b0d4e9dd7a13793f40c6cdd` | 93772 | 138 / 91 | 4684 |
| `default_like-3/` | `960e0e356d23c2386f1f9f94bb70ad338026631f8590440aab4706213d7465aa` | `a06079fc56964776c8cac79680c1d2f610cf39b0436d97de607cb7ffee1dd403` | `0495a7ea4186a39e3ab700d0b6e3515d1f85c7e63082b305dfb723786bd8c277` | 95908 | 137 / 91 | 4684 |

The six PIDs and `julia-pid-<PID>` identities are distinct. All telemetry samples and all child/component identities use the single CUDA UUID `65517e0e-91cc-af26-b0a2-5bd65612972f`. Every child has multiple `nvidia-smi` samples with `target_pid_present=true`. The maximum externally observed total device use is `4684 MiB = 4.57421875 GiB`, below the contractual `7372.8 MiB = 7.2 GiB` limit. All six internal conservative preflight gates also pass; their largest projected total is about `4.40705730766058 GiB`.

## Binary identity and payload integrity

The project readers independently accepted all 36 binary evidence files:

- 24 `O5P8EV2` files (CPU/GPU published plus CPU/GPU raw in each child);
- 12 `O5P8OS2` files (CPU/GPU oversolve in each child).

For every file, I rechecked magic, version, bounded header dimensions/counts, EOF/no trailing bytes, finite values/vectors, role, mode, repeat index, backend, namespace, contract SHA-256, matrix SHA-256, identity digest, file SHA-256, and recomputed payload SHA-256. All values match the component, child receipt, repeat metadata, and aggregate bindings. Published payloads are exactly `4450 x 48`. Raw/oversolve payloads preserve at least the requested 56 states (observed counts 56–62 because the block solver can return a block-complete tail); all raw gates were replayed over the entire persisted set, which is stronger than checking only the first 56.

## Independent numerical replay

The following maxima/minima were recomputed from persisted payloads against the independently rebuilt operators. They also agree with the aggregate summaries.

| Gate | Independent value | Limit | Result |
|---|---:|---:|---|
| Raw relative H residual, all CPU/GPU raw columns | `9.395790270711152e-9` | `1e-6` | pass |
| Raw Gram `norm(X'X-I, 2)` used by runtime | `3.2768523444285543e-12` | `1e-10` | pass |
| Raw Gram true spectral `opnorm(X'X-I, 2)` (extra check) | `2.2641583885225723e-12` | `1e-10` | pass |
| Smallest state-48/state-49 oversolve gap | `0.0029631794347128038` | energy clustering tolerance `1e-9` | all 12 CPU/GPU boundaries retained and closed |
| Refined CPU H residual | `8.302148605989504e-11` | `1e-6` refinement gate | pass |
| Refined GPU H residual | `5.226010388897592e-11` | per-child `max(10*CPU,1e-8)` = `1e-8` here | pass |
| Refined L² residual, CPU/GPU | `1.3706492190918298e-8` | `1e-6` | pass |
| Refined C₂ residual, CPU/GPU | `4.6495502488245855e-9` | `1e-6` | pass |
| Refined Gram operator norm, CPU/GPU | `2.2444121738124495e-12` | `1e-10` | pass |
| Direct CPU/GPU eigenvalue relative error | `7.771561172376096e-16` | `1e-8` | pass |
| Direct CPU/GPU labelled-projector sine | `4.2146848510894035e-8` | `1e-6` | pass |

The aggregate contains exactly six within-mode and nine cross-mode GPU comparisons. Independent replay found:

| Comparison class | Count | maximum energy spread | maximum labelled-projector sine | Limits | Result |
|---|---:|---:|---:|---:|---|
| Within mode | 6 | `8.881784197001252e-16` | `3.650024149988857e-8` | `1e-10`, `1e-7` | pass |
| Cross mode | 9 | `8.881784197001252e-16` | `4.712160915387242e-8` | `1e-10`, `1e-7` | pass |
| All repeat comparisons | 15 | `8.881784197001252e-16` | `4.712160915387242e-8` | `1e-10`, `1e-7` | pass |

## Schema, runtime acceptance, and encoding

- `Test-Json` accepted the final receipt against `schemas/phase1b_p8_repeat_receipt.schema.json`, the aggregate against `schemas/phase1b_p8_repeat_aggregate.schema.json`, all six child receipts against `schemas/phase1b_p8_repeat_child_receipt.schema.json`, and all six child components against `schemas/phase1b_p8_repeat_child.schema.json`.
- The dependency-free strict project JSON parser accepted all 21 JSON evidence files. Project runtime validators accepted the repeat contract, aggregate, all six child components, and all six child receipts; `_validate_child_receipt` also accepted every component/telemetry/evidence binding.
- A byte-level scan of all 39 text evidence files (21 JSON, 6 metadata, 12 logs) found zero UTF-8 BOMs. The strict parser source rejects duplicate object keys, trailing input, non-finite numbers, and a leading BOM; those failure semantics are also exercised in `test/runtests.jl`.

## Findings and scope boundary

Blocking findings: **none**. No repair is required for this bounded repeat-candidate evidence set.

Non-blocking observation: the raw field is named `raw_gram_operator_norm`, while the runtime computes Julia `norm(G, 2)`, which is the entrywise Euclidean/Frobenius norm for a matrix rather than `opnorm(G, 2)`. This does not weaken this result: the recorded maximum is already below `1e-10`, and the independently computed spectral operator norm is smaller and also passes. A future schema/report cleanup may rename the raw metric or switch its implementation and fixtures together, but that is not an evidence blocker here.

Final scope statement: the **N=6 `00p` p=8 repeat candidate passes independent review at clean HEAD `bcb2c657590d76825d2daef2c08f973fcef5e52f`**. No claim is made for other N=6 sectors, for the full N=6 sweep, or for full Phase 1/Phase 1b acceptance.
