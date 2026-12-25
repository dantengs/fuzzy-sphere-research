**Prospective verdict — CONDITIONAL PASS.** No definite launch-breaking defect or evidence of estimator contamination was found in the permitted source. Hold submission pending the independent numerical review and dispatcher’s hash checks.

**Engineering findings**

- Paths and lifecycle wiring are consistent. The intended sequence is `prepare → test → submit → monitor → collect` for `ic1`, commit its record, then repeat for `ic_check1`, followed by offline and live proof verification.
- The sample receives only `trial.py`, `measure.py`, `spectrum.py` and its case configuration. The reference receives only its own implementation and configuration. Both have empty input lists. Only the subsequent audit receives both authenticated outputs.
- The sample’s transitive imports are covered. The native library loader is never invoked by this sampling path. No supplied eigenvectors, tabulated answers, reference imports or adaptive parameter selection were found.
- The audit independently reconstructs sampling intervals, random draws, matrix blocks, generalized solves, deletions and statistical checks. It relies on the reference implementation for the selected ED energies and full symmetry operators. Its verification therefore has a defined independence limit.
- Snapshot reconstruction, immutable source comparisons, ciphertext hashes, receipt binding and committed review approval provide substantial provenance checks. `verify_seals.py` validates archive structure and ciphertext consistency without decrypting.

**Outstanding controls**

1. `campaign.py:132–134` checks stage membership only. It does not enforce affirmative prelaunch review approval. The dispatcher must enforce this externally.
2. `campaign.py:16` depends on the upstream `n12/bundle.py` exports and import-path setup. That file and `scale/run.py` are outside the review whitelist. Their compatibility remains unverified.
3. `proof.py:164–225` gates publication through committed approval and matching evidence. Same-account key access remains a procedural trust boundary. The supplied CLI exposes verification only, so the eventual authorized export caller requires separate review.

This was a static, blind review. Branch confirmation relied on the dispatcher because local Git access failed. No scientific execution, real-data validation, scratch access, decryption or modifications occurred.

## Prelaunch checks completed by dispatcher

The independent physics and numerical approval is bound to the original freeze with SHA-256 f49fcc8db92c04a04b0501caba0d19d7c0897746401787ca6d21599f5fc5e46e. The dispatcher checked both input lists, the two disjoint whitelists, all 20 source pins in Git and on disk, both case payloads and the task pins. Preparation and scheduler resource checks for the two jobs succeeded using the upstream bundle and lifecycle imports. The current batch is cleared for execution only. Review of the comparison, additional reference replay and export remains mandatory.

- Manifest 745e51c7c382bd380adbb836d9ef3b6d18690e61ea9658f6782a698b6118f823
- Resource check c54f06c1b755f4bb57c3e12abcdb359ba759d0ae23fdc8331d5af990a5e2e03f
