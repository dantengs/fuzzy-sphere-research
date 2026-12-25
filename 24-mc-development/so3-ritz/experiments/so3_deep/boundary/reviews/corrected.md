# Recheck of corrected launch and verification

**READY — previous HOLD resolved for zc2 pre-production.**

- Parent `validate_row()` restored before reconstruction.
- Exact inactive rows and columns enforced separately in both augmented matrices.
- Native inside-action recomputation correctly applies the uncompressed recurrence before compression and independently checks both upper rectangles.
- All 26 job labels, stage dependencies and check declarations agree. The final stage correctly excludes explicit controls.
- Live proof verifies required row coverage and rejects missing or duplicate rows.
- Builder, both C++ sources and native2 library match the recorded SHA-256 hashes.

**Library SHA-256**
`c0bdefa2a4a0f9374c1a1bccb056fb15c93ce033c8b73bc602656c14034343dd`

The native cross-check still shares the underlying recurrence operator. It provides implementation verification, with full independent explicit controls limited to the planned sizes.

Dispatcher-confirmed Git version used. Blind static review only. No scientific execution, physical data access or changes. Runtime and raw-outcome verification remain pending.

Frozen zc2 at 57f7c093ea63a50d7b17165b09f681c891b1cd3f. Request-only Slurm check succeeded for all three jobs. No application data entered that check.
