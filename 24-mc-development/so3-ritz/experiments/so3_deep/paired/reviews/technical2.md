# Technical preflight qc2

**GO for qc2 launch**, subject to the separate numerical review. No blocking engineering defect found.

- Independently matched all 41 pinned files, the C++ sources, builder, compiler flags and actual shared-library hash.
- Reconstructed the manifest byte-for-byte, the expected 22-member input bundle checksum, and all three worker freezes. Both scheduling receipts match exactly.
- Confirmed isolated sample, reverse and explicit inputs, both analysis modes, independent post-seal replay, and subsequent wave approval gates. No hidden numerical inputs identified.

| Job | Reconstructed freeze SHA-256 prefix |
|---|---|
| qca3 | `9445c1afa0efbb73` |
| qce3 | `02c1922c5bb11a21` |
| qcr3 | `50e8a63bcd1a78c4` |

**Nonblocking limitations:** The offline verifier trusts the recorded worker digest format. Live verification independently reconstructs it. Scheduling receipts are unsigned, and isolation assumes a trusted cluster account.

Reviewed snapshot `743da4d4`, manifest `3456a1b09aefff58…`. Branch ancestry relies on dispatcher verification. No experiment execution, archive access, physical data inspection, or filesystem changes occurred. Post-production authentication remains pending.

Scheduling checks only. This input is retired without any numerical submission following the separate numerical review.
