**Verdict — BLOCKED pending technical corrections.**

The plan defines 15 distinct producers and one comparison job. The producer labels, input mappings, dispatcher interfaces, expected filenames, JSON schemas, and publication table layout are internally consistent in the reviewed sources.

### Blockers

1. **Reference memory and plan compliance.** `reference.py:102–112,149–169` and `total.py:102–112,149–169` construct dense annihilation and pair-contraction tensors. This conflicts with the sparse-reference requirement in `plan.md:78` and creates substantial memory risk under the 4 GiB allocations in `plan.json:168–189`. Implement sparse contractions before submission.

2. **Incomplete source freeze.** `campaign.py:52–65` omits `penalty.py`, `publish.py`, and `verify_table.py` from the common frozen source digest. These scripts can consequently change between producer execution and certification without violating the shared snapshot check. Include them in the initial freeze.

3. **Release authorization gap.** `proof.py:153–225` permits direct plaintext retrieval through `verify(stage, publish=True)` without independently enforcing the penalty evidence checked by `publish.py:62–69`. Neither entry requires explicit user-authorized unblinding confirmation. Consolidate all release prerequisites before plaintext retrieval.

### Additional findings

- `verify_seals.py:97` accepts any matching manifest and record containing one through fifteen jobs. Require the exact stage-specific label sets.
- `proof.py:176–191` accepts additional approval fields, whereas `verify_table.py:89–90` requires an exact approval schema. Align these checks before release.
- `verify_table.py:121–122` checks consistency between verdict and failure flags without independently recomputing acceptance. Its certification scope should explicitly distinguish table integrity from independent acceptance verification.
- `penalty.py:21–35,77–79` accesses the sealed sample archive after comparison. Treat it strictly as a post-lock machine audit, separate from independent reference production.

**Scope.** Static, read-only review using dispatcher-confirmed branch identity because local Git access was unavailable. `replay.py` and dependencies outside the whitelist were excluded. No numerical execution, decryption, result access, network activity, or filesystem changes. 尚未进行真实数据核验。
