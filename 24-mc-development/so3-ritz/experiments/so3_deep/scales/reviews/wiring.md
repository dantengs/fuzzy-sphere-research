# Independent preflight of rank conventions and wave isolation

**Disposition: HOLD before freezing `us1`.** I found one definite campaign blocker and one rank-handling defect.

### Blocking findings

1. **Large-wave inputs will be rejected.** campaign.py:136 (`campaign.py#L136`) requires every prior file to cover the entire wave. The three pole files `blp9`, `blp11`, and `blp12` deliberately partition it. Validate disjoint coverage collectively by input kind. Fix this before the small wave because all waves pin the same sources.

2. **J rank-one handling contradicts the producer.** scale_audit.py:132 (`scale_audit.py#L132`) requires retained rank to equal the published root count. The original solver (`solver.py#L106`) can retain rank one while publishing an empty `J2` list. Reproduce its cutoff rule, use the one-column fallback, and distinguish cutoff-induced rank loss from exact dependence. This is a source-level defect without any inference about which sizes encounter it.

### Checks completed

- Verified all three waves’ worker, matrix-gate and comparison case definitions against the V2 source plan.
- Reviewed both orbital traces, component interpolation, full Hamiltonian insertion, signed residual squares, sensitivity accounting and independent rational reconstruction.
- Confirmed the revised matrix authentication precedes access to legacy inputs. The revised wave boundaries also prevent premature loading of later batches.
- Traced source pinning, ciphertext receipts, archive membership, runtime binding and approval gates.

The two trace implementations share the rotation and Hamiltonian kernels. Their agreement cannot independently certify the fourth moment beyond explicit validation coverage.

**Review scope:** Read-only source review using the dispatcher-verified branch. No scientific execution, physical data, archives, decryption, remote operations or writes. Actual raw-outcome verification remains pending. 尚未进行真实数据核验。

The final group now binds the disjoint union by archive kind. The J gate now reproduces the producer rank including zero image and cutoff and keeps a separate one-column diagnostic for a missing two-column pencil.
