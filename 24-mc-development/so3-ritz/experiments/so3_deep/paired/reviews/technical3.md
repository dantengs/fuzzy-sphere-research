# Third technical review, frozen qc3 submission

**PASS — approve qc3 for the first blind batch only.** I found no technical blocker or evidence of manipulation in the authorized preflight materials.

### Independently verified

| Check | Finding |
|---|---|
| Frozen commit | `5144e2d80b1a33912658f896b074ec2dfec853a5` |
| Manifest sources | All 59 SHA-256 digests matched |
| Native library | SHA-256 matched the build receipt and both worker manifests |
| Submission package | Reconstructed digest matched the recorded digest across 22 expected members |
| Worker freezes | All three independently reconstructed pins matched |
| Scheduler preflight | `pins.json` and `tested.json` matched byte-for-byte |
| Synthetic matrix4 | All 12 source hashes, launch payload, command and approval bindings matched |
| Synthetic scheduler | Job `31147`, `COMPLETED`, exit `0:0` |
| Final consistency check | All 63 reviewed text files remained unchanged |

### Verified freeze digests

| Worker | SHA-256 |
|---|---|
| qca3 | `c65e1df5c84646712e4bc0367d9261f7f7ef9c6e69e2b7900f48b525e839390f` |
| qce3 | `a600d50f671d990a6d0f08e3341214d945081185c1af570b92ed8d2abdb4e7ea` |
| qcr3 | `63b9d8748c26ba1a025d483f5e25887b90e5369a49171b5e2817486267d38b92` |

Manifest SHA-256
`0fe712beca3fa8c8e4ec2a7690b0bb9f0f604220d5b06cb9d88049ce123847d2`

Reconstructed submission SHA-256
`aebbe0bf79228e449e6b8d94d1e3b21fb12ce722b917888f7316881ed742d950`

Native library SHA-256
`860d48214b7fe4eac8b38a718a2669d106813479b6486fb885eead44a1c33aef`

### Isolation and approval gates

The three producer snapshots have empty input mappings. Their mode-specific imports and metadata inventories match the frozen files. The explicit worker has no native trial library. The subsequent auditor receives all three authenticated producer inputs, with matching case definitions and source hashes.

The next batch requires the committed `qc_check3` proof, matching review approval and renewed live verification. I found no outcome-dependent selection path in the reviewed submission workflow.

### Residual risks

- **BLAS enforcement.** [proof.py, lines 47–52](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/proof.py#L47) checks thread counts without requiring a nonempty BLAS inventory or confirming Haswell architecture. The synthetic launcher enforces both. Verify the actual runtime architecture during post-test review before approving expansion.
- **Scheduler evidence.** [engine.py, lines 360–388](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/engine.py#L360) records successful resource checks through the freeze pins. These receipts cannot independently authenticate the live scheduler response.
- **Trust boundary.** Hashes and encrypted receipts provide integrity checks. Shared-account access and shared native machinery remain limitations against coordinated fabrication. Independent explicit verification and post-test review remain important.

Git ancestry relied on dispatcher verification because local Git commands were restricted. I reconstructed the expected submission digest without opening any archive. I did not load the native library, execute scientific code, access physical data, contact the cluster or modify files.

**Authorization recommendation:** proceed with the exact frozen qc3 submission. Keep subsequent expansion and release gated on independent post-test source and raw-evidence verification. Real-data verification remains pending.

The dispatcher also independently checked the native digest and observed REQUESTS_OK for the frozen three jobs. Verify active BLAS runtime metadata separately after each wave.
