# Independent failed job and synthetic environment review

**Verdict — GO for portable3 Slurm smoke rerun only.** No physics-code change, outcome-dependent selection, or reference-input injection was found.

- **Portable2 failure confirmed at source level.** Job `30115` recorded `FAILED`, exit `1:0`. Reversing only the import fix reproduced the original wrapper SHA-256 exactly, placing the failed Fernet import at line 31. The collector, launch receipt and failure-marker hashes match.
- **Environment fix passes review.** The wrapper matches `engine.py`’s dependency search order and requires cryptography `36.0.1`. The synthetic Fernet round-trip receipt is consistent with the source. Compute-node execution remains unverified.
- **Archive integrity passes.** Independently verified the release ZIP, seven members, CRCs, manifest and all five Python sources byte-for-byte.
- **Raw-output binding passes static review.** `study/complete.py:183–185` requires the portable3 raw ZIP digest to equal the retained portable2 digest. The quarantined bytes themselves were inaccessible under the review restrictions.

| Verified item | SHA-256 |
|---|---|
| Portable3 wrapper | `d72afa6628ae5a32ebeb60545bf669028b135655b5f97dbaf399d331e38cb253` |
| Release ZIP | `6c3f311e431b409a53fe61052f2461a5677a152b767901ac019aa246fcb1be77` |
| Portable2 failure receipt | `82d0284f8dbcb780f2156f971f818552f7cc02a0fcb730881214c4d8b1dd8161` |

**Hardening finding.** `collect_smoke.py:27` interpolates receipt-controlled filenames into a remote shell command. Require the exact three expected filenames before collection. This is a potential injection path if the launch receipt is tampered with.

Git access was restricted, so I relied on the dispatcher’s branch verification. No scientific execution, remote access, writes, decryption or physical-output inspection occurred. Portable3 outcome approval remains pending independent post-run verification.
