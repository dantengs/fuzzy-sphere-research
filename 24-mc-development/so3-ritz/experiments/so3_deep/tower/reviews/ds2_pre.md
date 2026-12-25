# Preflight findings before dipole submission

**HOLD — one remaining verification gap before ds2 submission.**

| ds1 finding | Review |
|---|---|
| Missing verifier CLI | Resolved |
| Normalized vector differences, including `z` | Resolved |
| Independent moment and flag verification | Substantially resolved, with one gap |

`dipole.py:155–163` and `moments.py:78–86` compare each normalized pairing weight against the upstream weight, but never directly against each other. Both can pass individually while their mutual difference exceeds the registered tolerance. This can suppress `t_SENSITIVE` and affect subsequent slope eligibility. Add the direct comparison in both implementations and restage.

**Integrity checks passed.** All 25 pinned files, eight ds2 archive members, both upstream archives, and the independently reconstructed freeze digest matched. Both inputs bind exclusively to approved analytic trial jobs. No reference-data leakage, circular dependency, or evident resource blocker was found.

- Commit `db76217e4cd7b9f3ea0059667dddaf0a2b63d4e6`
- Manifest `aa9a343c4ad1e1fe045b74d5e1d7a42f7a2ef811aadb0cff66368fa476255aad`

Branch verification relied on the dispatcher. No scientific code was executed, files modified, or physical outputs accessed. Raw outcome verification remains pending production.

This group was never submitted. The direct weight comparison was added to both implementations before ds3, with unchanged bounds.
