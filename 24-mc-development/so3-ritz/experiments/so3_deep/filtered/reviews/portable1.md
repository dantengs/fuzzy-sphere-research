# Independent smoke audit for release 1.0.0

**Independent blind review: technical PASS for the N=3,4 standalone smoke test.** No evidence of cheating, reference-data injection, or inconsistent receipts was found. Independent raw-outcome verification remains pending.

### Evidence verified

- Recomputed SHA-256 for both launch scripts, all six packaged files, the manifest and the release ZIP. All matched.
- Independently decompressed all seven ZIP entries, verified CRCs, file attributes, names and byte-for-byte agreement with the authorized sources.
- Matched the CLI help and three invalid-input test digests against independently reconstructed messages.
- Confirmed the standalone calculation uses analytic seeds and projected Krylov diagonalization without external ED or MC inputs.
- Verified the launch record and canonical status digest against the final receipt.

### Slurm reconciliation

| Field | Verified receipt |
|---|---|
| Job | `30070` |
| Node | `example-node-384-3` |
| Requested CPUs | 1 |
| Allocated logical CPUs | 2 |
| Tasks / nodes | 1 / 1 |
| Threads per core | 2 |
| State / exit | `COMPLETED` / `0:0` |

The corrected collector interpretation is internally consistent with whole-core SMT2 allocation. The original equality check was erroneous. The receipt alone cannot establish actual CPU affinity or runtime BLAS thread counts.

### Evidence hashes

| Artifact | SHA-256 |
|---|---|
| Release ZIP | `4224ff6071bc5c884b7d983f51162d88546667f70017330590b6e01c561a486c` |
| Launch receipt | `c2271442fdaf8a780db81e7f67eb459806a1db5b8fa0ca923c7229c9d7b7c19e` |
| Final receipt | `8212b3709634e6ed46d2696d3606348c80b06fc036d068e22990e37ce93d660e` |
| Canonical status | `f3d8dbf82fb1d362f0e5f9d587c06b1dfa3c02b42018ebbe183bd9fcefa6bca3` |
| Recorded trial digest, pending comparison | `2799ae6623c827dbefe9539d45637eeed752888a18f11b34c71735478a274430` |

### Remaining risks

- `smoke_trial.py` deletes its temporary output. The recorded output hashes therefore could not be independently recomputed from retained raw artifacts.
- The status digest covers the status object alone. Independent scheduler provenance and the collector recovery procedure were unavailable for direct verification.
- The smoke validator checks the expected rows but does not explicitly reject extra trailing channel records. This is a minor coverage gap.

The planned comparison should hash the canonical ordered list of the two authenticated trial workers’ `result` objects, using compact sorted-key JSON without a trailing newline.

Git access was restricted, so I relied on the dispatcher's branch verification. No scientific execution, physical-result inspection, network access or modifications occurred. **Scientific acceptance remains withheld until the independent outcome comparison succeeds.**

The reviewed working files for this run are recoverable from the launch commit in portable1_job.json. The CLI is hardened separately, with the same mathematical sources and new smoke and archive IDs.
