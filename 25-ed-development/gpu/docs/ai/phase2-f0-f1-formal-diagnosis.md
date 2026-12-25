# Phase 2 F0/F1 formal evidence diagnosis

Date: 2026-09-10

## Verdict

The clean-HEAD formal `P2-F0` CPU and `P2-F1` CUDA fixture evidence passes the
frozen contract, JSON schemas, semantic replay, independent numerical replay,
content-hash and provenance audit, external PID-bound telemetry checks, and
adversarial evidence tests. The independent verdict is **pass** with high
confidence and no disagreement or minimum fix.

This accepts fixture-level correctness and evidence integrity only. It
authorizes execution of `P2-N4`; it does not assert an O(5) N=4 result and does
not authorize N6, eigensolve/cache publication, streamed tiling, multi-GPU,
production, or performance claims.

## Accepted evidence set

All three accepted wrappers bind clean branch `codex/phase2-half-csc-cuda` at
HEAD `83ad653f60fb27175cd99b09962a37f1edd75496`, contract SHA-256
`aab94fb9a9edf7d7f40d2a31a883a5929688b2db781d47ce1242644282e8642c`, and
source-manifest SHA-256
`77e6d12fed07363cc69cac796bdc4707ee22bb019fea3d907244fd96cd5f1b93`.

| Stage/backend | Formal wrapper | Wrapper SHA-256 | Receipt SHA-256 |
|---|---|---|---|
| P2-F0 CPU | `results/phase2-half-csc/20260909T171905108Z-53b6c5a2/phase2_formal_evidence.json` | `2adc1b55e5a37d2b3bf861db3f64d967e064638453f42fffb477974628a7cc2d` | `08128f8fe1b0551cd94ff17742e17ace3b0047206fef38fb0ffef90b040b5342` |
| P2-F1 upstream full-CSC CUDA | `results/phase2-half-csc/20260909T171803779Z-bef21ba9/phase2_formal_evidence.json` | `41fa2708afe51408c19c19deb26d7783115aeaba57f2680b2bda265269105ea3` | `348dfd51d129e053e6ac6bc70bc70bd7c4f0b33f8fb5a8a9b9af9761ea6a744e` |
| P2-F1 resident half-CSC CUDA | `results/phase2-half-csc/20260909T171831639Z-d8997b8d/phase2_formal_evidence.json` | `99d69a731f0c9ac4a779d5f74985c06e3b35050f2bb52d4b163ef949a1437354` | `7fd446de8e302a308cee075f329b7a3c08867502c041f6abc355a89c020d2a57` |

Independent review:
`results/phase2-half-csc/20260909T171905108Z-53b6c5a2/phase2_f0_f1_independent_review.md`,
SHA-256 `4dc8a5996db745cac66376fd7196888dc7378fec6fa24b7e0c0218722ff94b01`.

## Replayed gates

- All wrapper/reference/source hashes match and all six schemas pass.
- All three semantic replay commands return `PHASE2_FORMAL_EVIDENCE_PASS`.
- Independent replay covers 120 comparisons with zero metric, output-hash,
  identity, or storage mismatch.
- Maximum matvec relative error is `1.552610484487826e-16`; maximum bilinear
  Hermiticity defect is `1.4490376169036472e-16`; repeat spread is zero.
- Upstream telemetry recomputes to 4844 MiB with 15/15 PID-bound samples;
  half-CSC telemetry recomputes to 4860 MiB with 39/39 PID-bound samples.
- Focused implementation tests pass 152/152 and formal-evidence adversarial
  tests pass 21/21.

The raw evidence stays unchanged with component status `computed_unvalidated`.
Acceptance is carried by the immutable independent review. Partial sibling
runs produced while hardening the harness remain preserved and excluded.

## Next gate

Run all seven frozen O(5) N=4 sectors through CPU, upstream full-CSC CUDA, and
resident half-CSC CUDA matvec routes under the same exact representation,
identity, receipt, hash, replay, and PID-bound telemetry requirements. Stop at
the N4 checkpoint for independent review before considering any wider scope.
