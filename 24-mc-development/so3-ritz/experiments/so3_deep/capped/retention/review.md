# Independent sealed post-test check of the retained spaces

**Technical verdict — GO for the digest-bound `retention1` diagnostic**, relying on the dispatcher’s authenticated numerical replay. No blocking mathematical or implementation defect was identified. Independent verification of the current local CSV bytes remains incomplete.

| Review item | Verdict |
|---|---|
| All eight pinned source and evidence hashes | PASS |
| Receipt and three scratch JSON files | PASS |
| Scheduler provenance, all 11 supplied fields | PASS |
| Projection and generalized eigenvalue calculation | PASS |
| Independent Decimal reconstruction | PASS with qualification |
| Original thresholds, ordering and missing-root handling | PASS |
| Independent raw-matrix replay | PASS per dispatcher |
| Direct local CSV digest | Unavailable |

The independently recomputed receipt SHA-256 matches the supplied offline verification exactly.

`712cc3c3076f83623c83aa97fce19243377e628465be27a966da2aae4b8bc1c6`

**Remaining integrity risks**

- `cluster.py:177–192` rereads files after validation when constructing the receipt. This creates a possible substitution window. The stored digest bindings agree.
- `cluster.py:128–136` permits cached scheduler evidence. The fresh exclusive directory and separate live scheduler query mitigate this risk for job `30578`.
- Both numerical implementations use binary64 metric eigenspaces. Decimal contractions and separate small-pencil algorithms provide meaningful but incomplete numerical independence.

The shell provisioning service and subsequent approval requests failed for both authorized CSV hashing methods. The worker and receipt record the same CSV digest, but I could not independently rehash it. Branch identity likewise relies on the dispatcher.

Approval applies exclusively to the authenticated diagnostic and preserves every original row. No scientific code was executed, archive opened, CSV parsed, or file modified.

The dispatcher subsequently hashed the current local CSV with PowerShell Get-FileHash and the remote CSV using sha256sum. Both match both signatures in the committed receipt, adf5185560f9c52829895ae3edebdd041767abebb7558ec835bf2bef6bfdadbf. The digest of the same byte buffer is checked before parsing. A separate scontrol query by the dispatcher while the scheduler held the record also matched job 30578 in the new retention1 directory. The independent reader was executed on the archived raw matrices on collection and again after the receipt was committed.

~~~text
python -I -B experiments/so3_deep/capped/retention/cluster.py verify retention1
PASS retention1 30578 1680 712cc3c3076f83623c83aa97fce19243377e628465be27a966da2aae4b8bc1c6
~~~

This is a post-publication diagnostic. It does not change any of the original records or turn the observed energies into bounds on scaling dimensions.
