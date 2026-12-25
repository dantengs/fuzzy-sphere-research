# Checks before acceptance of the historical reconstruction

**No demonstrated launch blocker for cs9.** Two requested corrections are implemented. Historical verification has one remaining integrity gap.

| Check | Finding |
|---|---|
| Uniform threshold | **Pass.** Both producers require norm strictly greater than \(10^{-12}\). The audit independently checks eligibility and rejects threshold crossings. |
| Uncentered vectors | **Pass.** `control_replay.py:203–207` and `control_audit.py:180–186` compare all three raw vectors on their respective archived vacua. |
| Historical Git snapshot | **Partial.** `repeat_control.py:58–79` checks every listed historical Git blob, but does not independently require the complete historical whitelist or explicit inclusion of `plan.json`. |

**Residual risk.** Before accepting the historical comparison, require the exact expected source set and bind archived job payloads to their corresponding Git blobs. The current verifier trusts the historical manifest for that mapping.

**Evidence verified.** All 19 source hashes matched, along with all 12 archive members and four job configurations.

- Commit `781ebda946c0f4baaab05d779e9f923c9ec5165b`
- Manifest SHA-256 `c74f3051232a1c18046f0c232d188ac9fb74fa84c0cc397bf4785170c02f7939`
- Input tar SHA-256 `a1b63ea7ef7ad88285169151e66a4c88f102fdae2e48e4d20588cff236e289f9`

Git access was restricted, so I relied on dispatcher branch verification. No scientific code execution, writes, physical data access or raw-outcome verification occurred. This is pre-run clearance for the targeted changes only.

The historical verifier now requires the full independently reconstructed 19-source whitelist, both original plans, their exact Git blobs, all script-to-job mappings, source-object digests and expected case bytes.
