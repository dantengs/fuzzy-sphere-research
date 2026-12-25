# Phase 2 P2-F0/P2-F1 independent evidence review

Review date: 2026-09-10  
Project state: Phase 2 formal F0/F1 evidence, 2026-09-10  
Reviewer role: fresh independent evidence replay and contract review  
VERDICT: **pass**  
Confidence: **high**

## Gate decision

The three nominated evidence bundles pass the frozen Phase 2 v2 contract, both
JSON schemas, direct hash/provenance replay, semantic verification, telemetry
reduction, focused negative controls, and an independent numerical/output-hash
recomputation.

**P2-N4 is authorized as the next validation stage.** This authorizes only
running the seven frozen O(5) N=4 sectors under the existing contract. It is not
a P2-N4 result and makes no P2-N6, production, performance, streaming, cache,
multi-GPU, eigensolver, endurance, or hardware-purchase claim.

First disagreement with the nominated evidence: **none**.  
Minimum fix required: **none**.

## Decisive evidence

### Checkout and provenance

- Independent pre- and post-replay Git checks found a clean worktree on branch
  `codex/phase2-half-csc-cuda` at
  `83ad653f60fb27175cd99b09962a37f1edd75496`.
- All three wrappers, components, and receipts bind that exact branch, HEAD, and
  empty Git status.
- All three bind the same contract, source manifest, `Project.toml`, and
  `Manifest.toml` hashes. Every source-manifest entry was rehashed from the
  current clean checkout and matched.
- Every wrapper-referenced direct leaf was independently rehashed; mismatch
  count was zero for every bundle. No nominated evidence leaf is a
  symlink/reparse point.
- The exact formal command is cross-bound among wrapper, component, and receipt,
  as are process identity, environment, matrix identities, timings, execution
  attestations, comparison fields, logs, and component artifact hash.

### Schema, semantics, and coverage

- PowerShell Draft 2020-12 validation passed independently for all three formal
  wrappers and all three receipts.
- The checked-in fail-closed semantic verifier was rerun on each nominated
  bundle and returned `PHASE2_FORMAL_EVIDENCE_PASS` three times.
- Each receipt has the exact five-fixture by eight-vector cross-product (40
  unique keys): `diagonal-4`, `offdiagonal-2`, `tridiagonal-5`,
  `empty-columns-6`, and `zero-3` crossed with three SplitMix64 random vectors
  and five boundary vectors. Coverage is exactly 8 vector cases, 3 bilinear
  pairs, and 3 repeats per fixture. Matrix-identity keys are exactly the same
  five fixtures.
- P2-F0 uses the CPU full-CSC candidate against the independent dense CPU
  oracle. P2-F1 upstream uses the CUDA.jl full-CSC candidate against CPU.
  P2-F1 half-CSC uses the project resident half-CSC CUDA candidate against
  upstream CUDA. Backend IDs and namespaces are the exact distinct contract
  tuples.
- Receipt and recomputed data are FP64 throughout. Canonical payloads have
  `UInt64` column pointers, `UInt32` row IDs, and one-based origin. Focused tests
  cover malformed pointers/rows, overflow and narrowing, explicit zero,
  nonfinite values, Float32 rejection, diagonal/off-diagonal semantic
  mutations, fallback markers, and receipt mutations.
- All recorded setup, kernel/compute, and total timings are finite and positive;
  both CUDA receipts additionally have positive H2D and D2H timings.
- Scalar indexing, unified-memory fallback, host-compute fallback, and cache I/O
  are all false. The resident half-CSC receipt reports
  `full_matrix_materialized=false`; the replayed resident backend contains only
  `n`, `colptr`, `rowid`, `values`, and setup timing fields. Full
  materialization is true only for the two explicitly allowed full-CSC
  references.

### Independent numerical and raw-hash replay

The numerical replay rebuilt the five canonical fixtures, checked the exact
half arrays and reconstructed full matrices, regenerated all deterministic
vectors, ran the three candidate routes, recomputed the contract denominator
`max(norm(reference), norm(candidate), 1.0)`, all three bilinear pairs, and all
three repeats, and compared the result to the raw component rather than trusting
receipt pass flags.

| Stage / candidate | comparisons | max matvec relative error | max bilinear defect | max repeat spread | raw metric mismatches | embedded hash mismatches |
|---|---:|---:|---:|---:|---:|---:|
| P2-F0 / `cpu` | 40 | `1.552610484487826e-16` | `1.4490376169036472e-16` | `0.0` | 0 | 0 |
| P2-F1 / `upstream_cuda` | 40 | `0.0` | `1.4490376169036472e-16` | `0.0` | 0 | 0 |
| P2-F1 / `half_csc_cuda` | 40 | `0.0` | `1.4490376169036472e-16` | `0.0` | 0 | 0 |

The embedded-hash comparison covered every vector hash, CPU output hash,
applicable upstream output hash, candidate output hash, and all five full/half
matrix identities. Identity mismatches, storage mismatches, and comparison pass
derivation mismatches were also zero. All numerical values are below the
`1e-12` limits.

### External GPU telemetry replay

Both CUDA logs bind the RTX 4070 named in the receipts and normalized UUID
`65517e0e-91cc-af26-b0a2-5bd65612972f`. Each prelaunch baseline has PID 0 and
`target_pid_present=false`; each PID-bound baseline is the first sample. Every
sample has the expected PID/device/name, finite in-range fields, and a timestamp
inside the component process interval.

| Candidate | PID | process interval UTC | first PID-bound baseline UTC | samples / target-PID samples | recomputed peak | limit | result |
|---|---:|---|---|---:|---:|---:|---|
| `upstream_cuda` | 46344 | `2026-09-09T17:18:10.082Z`–`2026-09-09T17:18:12.901Z` | `2026-09-09T17:18:10.405Z` | 15 / 15 | 4844 MiB | 7372.8 MiB | pass |
| `half_csc_cuda` | 59892 | `2026-09-09T17:18:37.876Z`–`2026-09-09T17:18:44.647Z` | `2026-09-09T17:18:38.210Z` | 39 / 39 | 4860 MiB | 7372.8 MiB | pass |

The recomputed counts, peaks, and Boolean gates exactly match both telemetry
files and receipts.

### Tests and sibling isolation

- `test/phase2_runtests.jl`: 152/152 passed (82 + 20 + 17 + 3 + 30).
- `test/phase2_formal_evidence_runtests.jl`: 21/21 adversarial checks passed.
- There are ten direct run directories under `results/phase2-half-csc`. Only the
  three exact requested IDs at HEAD `83ad653...` were accepted here. Five older
  complete-looking wrappers bind earlier Git heads and were not substituted.
  `20260909T171159933Z-cb4bbbe8` and
  `20260909T171307846Z-c980c66f` are partial: both lack the formal wrapper,
  receipt, and telemetry. They cannot be confused with or promote the nominated
  evidence; no sibling wrapper status was used as acceptance evidence.

### Execution-environment limitation

The normal sandbox denied Julia's local `git`/CUDA helper subprocess pipe with
`EBADF`; the first sandboxed adversarial run also encountered Windows temporary
file cleanup `chmod EINVAL`. Approved unsandboxed reruns of the same checked-in
commands completed successfully: all three semantic verifiers passed, the
adversarial suite passed 21/21, and the independent CUDA numerical replay
passed. This was a runner limitation, not an evidence mismatch. No raw JSON,
log, telemetry, component, receipt, or wrapper artifact was modified.

## Exact reviewed SHA-256 values

### Nominated bundles

| Run ID | File | SHA-256 |
|---|---|---|
| `20260909T171905108Z-53b6c5a2` | `phase2_formal_evidence.json` | `2adc1b55e5a37d2b3bf861db3f64d967e064638453f42fffb477974628a7cc2d` |
|  | `phase2_receipt.json` | `08128f8fe1b0551cd94ff17742e17ace3b0047206fef38fb0ffef90b040b5342` |
|  | `phase2_component.json` | `045fba96daf75a58104f991e0cbcdea50caaaa01815edec62084d130eda464b9` |
|  | `stdout.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
|  | `stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
|  | `external_gpu_telemetry.json` | `e5169d1bf184e236b4ebe6f2af5e3f41978a8b037489e120ce2fe7c6241da35c` |
|  | `source_manifest.json` | `77e6d12fed07363cc69cac796bdc4707ee22bb019fea3d907244fd96cd5f1b93` |
| `20260909T171803779Z-bef21ba9` | `phase2_formal_evidence.json` | `41fa2708afe51408c19c19deb26d7783115aeaba57f2680b2bda265269105ea3` |
|  | `phase2_receipt.json` | `348dfd51d129e053e6ac6bc70bc70bd7c4f0b33f8fb5a8a9b9af9761ea6a744e` |
|  | `phase2_component.json` | `c2c1de218a725983fc7ee38da7ae2f8e6df0af6aacdc51e3a6670ab5a380b557` |
|  | `stdout.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
|  | `stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
|  | `external_gpu_telemetry.json` | `4b87392338ee76f3ad3817b14102965ac4b8dc2ae5e12bb613287dfb7d2429da` |
|  | `source_manifest.json` | `77e6d12fed07363cc69cac796bdc4707ee22bb019fea3d907244fd96cd5f1b93` |
| `20260909T171831639Z-d8997b8d` | `phase2_formal_evidence.json` | `99d69a731f0c9ac4a779d5f74985c06e3b35050f2bb52d4b163ef949a1437354` |
|  | `phase2_receipt.json` | `7fd446de8e302a308cee075f329b7a3c08867502c041f6abc355a89c020d2a57` |
|  | `phase2_component.json` | `5219daa90ebea65e0c87aa7334172988351cc0fac7bf666cb5bf7e062170e228` |
|  | `stdout.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
|  | `stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
|  | `external_gpu_telemetry.json` | `814b5c5ba34c6a7c82a9bc802d84200c0f600fa1b64de0016f2570c158d04cd4` |
|  | `source_manifest.json` | `77e6d12fed07363cc69cac796bdc4707ee22bb019fea3d907244fd96cd5f1b93` |

### Bound source, environment, and reviewed tests

| File | SHA-256 |
|---|---|
| `docs/ai/phase2-half-csc-contract.json` | `aab94fb9a9edf7d7f40d2a31a883a5929688b2db781d47ce1242644282e8642c` |
| `docs/ai/phase2-half-csc-contract.md` | `ef53f8c282dccb4e944be05755936639dda22f773531404beb3f00f1aa00f02b` |
| `schemas/phase2_half_csc_poc_receipt.schema.json` | `dad3482d7e65c4bb637a57cfd15ee9a9ca424f1af4726fe1d1aa5df6b4a0cd4e` |
| `schemas/phase2_half_csc_formal_evidence.schema.json` | `8d2f114bada16eed0a8b72fc6cb6d17bee4cdf6afbdef285791957c258968420` |
| `scripts/Phase2HalfCSC.jl` | `260412862977b4577baaf5198f0f9d8ba51f6bf976260a434ac007224101f081` |
| `scripts/Phase2FormalEvidence.jl` | `74813fe2f1695db41b1906978b60fdb921e16bc46ae93770986270317ec09030` |
| `scripts/run_phase2_half_csc_formal.jl` | `a24004b3bd7aadddfab995b0ca39a30db25235c41f57a1befae4d5fd232de4e7` |
| `scripts/run_phase2_half_csc_formal.ps1` | `d8b31fe301406774c34e2672a777589c9483b959a8d56cdcb34efeccb97c78f2` |
| `scripts/verify_phase2_half_csc_receipt.jl` | `352d84b54914d0bb73497f266faa4707c31dc4415d7b77054099677585115e11` |
| `scripts/verify_phase2_half_csc_receipt.ps1` | `ccf5c8b07949e2c95a80fef64763b6295c12931868ffe18dc156e8b8a306306c` |
| `scripts/verify_phase2_half_csc_formal_evidence.jl` | `039298a0cfae24d2ec7886bb94baf436cfd2c9b6489ebfa3e3fc3e02f94feae1` |
| `Project.toml` | `f43fdd7fd660fde435aca7c2e0b72e706eecf6bb7ca6afede44618ca527dcd68` |
| `Manifest.toml` | `a19b97636b1a4fc437668a185938279c230c6d3a880a62f0ffaaeb4b5bc3b819` |
| `test/phase2_runtests.jl` | `a8ed2d2a8b470964015dd52b7fca0abf68c68c94fb1f0a9090c23c0a30d9b517` |
| `test/phase2_formal_evidence_runtests.jl` | `808cfbeb5216a4c6d97a923fca60ab900fcc272b56539bb03048b24d921399aa` |

### Recomputed synthetic matrix identities

| Fixture | full-matrix SHA-256 | half-payload SHA-256 |
|---|---|---|
| `diagonal-4` | `6662208bc511ad7ae6c76df420c7b6349c518d6c5052a75a6f443adc095b0d98` | `d74a7a4fd961cbe6b64e7ca5655b27e1b1e3ef0629cb19e067a1f354f8101a0c` |
| `offdiagonal-2` | `68158c9ff491588bf956df0334960958089d5ea985afca1411051492779637c2` | `38912e308ea43bcc916d47408c3e1d1b0a5dedfa1fd180422b7c559d27d0cd8e` |
| `tridiagonal-5` | `45ed27a69ab925978e61da9119e48f799a7eac8f37032e5850ca3818dbde7c5b` | `eac9ffea9ff2e01cbf545b8b462a5d3a8cfbafaac7a4621aa6cc3d7763146a95` |
| `empty-columns-6` | `929af3300cb5f6392e2ab668b2970f6e9c505aa6b8e13d55d4dd76ece8aba160` | `d234122ffafac9e143d6fee4393df2a870cf2f92bddf629372c7ca85e0b0de6e` |
| `zero-3` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` | `3aedf757ebd7f0fdffaaa3e754f76fdee93b067f8181bf24fe2324fa2bf86efc` |

This review artifact is intentionally not included in its own SHA-256 table.
