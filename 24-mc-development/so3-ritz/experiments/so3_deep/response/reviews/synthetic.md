# Independent review of artificial replay tests and preconditions for publication

**Verdict — HOLD for release.** I found one deterministic publication blocker. The corrected spectrum replay is substantially stronger, and I found no evidence of selective root substitution or reference-spectrum injection.

### Findings

| Severity | Finding |
|---|---|
| **Blocker** | `response/verify_release.py:85–94,166` expects 47 capped publication sources. The capped publisher supplies 48. The missing entry is `experiments/so3_deep/capped/design.md`. Add `design.md` to the capped `copy` set before constructing `core`. |
| Medium | `replay_spectrum.py:127–155` independently reconstructs vacuum and cluster boundaries, but still requires agreement with archived vacuum classification and independently recomputed norm signs. Near numerical thresholds, this can reject an otherwise faithful publication. It fails closed. |
| Medium | `publish_response.py:217–218` writes the readable bundle and prints `RESPONSE VERIFIED` before the separate release verifier runs. Keep the bundle quarantined until independent verification passes. |

### Corrected checks

- **Full spectrum:** All retained transformed roots undergo independent reconstruction, ordering, prefix and monotonicity checks.
- **Clusters:** Multiplicity and aggregate weight are independently reconstructed.
- **Inventory:** All 50 response publication source paths agree. The capped discrepancy above remains.
- **Directory membership:** Recursive exact membership checks reject unexpected files, empty directories and symbolic links.
- **Tickets:** Publisher and verifier now use matching ticket policies.

### Independent technical evidence

Both response proofs matched all 31 source pins. Three available capped proofs matched all 26 source pins each, six record hashes and 11 job receipts. The available approval bindings also matched.

| File | SHA-256 |
|---|---|
| `verify_release.py` | `bbae5258613f4b420fb50299fe412a5a67e7737ebcb751aeac5e3516178d434a` |
| `replay_spectrum.py` | `87036c3bcce94943f0eff9ddb684cca6256f0ffe6940370ba4b0a1e33a8da567` |
| `test_replay.py` | `9dc2ef3c575def7bf31943473edbc7d71e9dfd12942cb4cb1fdbf73f8a0fc7d0` |

**Synthetic test:** Source inspection confirms six artificial cases and five rejection mutations. The command runner failed before Python started, and escalation requests failed. I therefore cannot independently certify the dispatcher’s reported PASS. The test also does not exercise the publication inventory mismatch.

**Outstanding prerequisites:** The `vd_check1`, `ve_check1`, `vf_check1` approvals and final capped group evidence were unavailable at review time. Subsequent submissions remain subject to their existing approval gates.

Git access was restricted, so revision identity relies on the dispatcher. No files were changed, archives opened, physical data accessed or scientific calculations performed. **尚未进行真实数据核验。**

The dispatcher executed the committed test with a single BLAS thread at e7d91836d4da9e9bd4691aa490ee56ea0cee2db9 and observed `PASS synthetic cases 6 rejected 5`. The other pre-publication review also identified the missing design key. Commit 71cd060 added it to the required manifest. The next revision additionally verifies the design copy inside the archive. Files remain quarantined until the independent verification, receipt and review note have been completed. The staging program does not confer release approval. Boundary disagreements block publication even if attributable to arithmetic.
