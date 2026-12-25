# Independent preflight review of the filtered control

**Blind review verdict — no blocking numerical or input-isolation bug found for `fs1` at `6aee229`.** Two verification gaps remain relevant to subsequent approval.

### Findings

- **Ordered-spectrum verification is not mandatory in the automated gate.** check_order.py (`check_order.py#L58`) implements it, but campaign.py (`campaign.py#L84`) and proof.py (`proof.py#L130`) do not require its receipt. Require that evidence before approving expansion or release.
- **The initial multi-column block lacks the stated strict Frobenius check.** ladder.py (`ladder.py#L27`) uses a looser initial tolerance, while the strict check at line 71 applies to subsequent blocks. The symmetry-subspace check constrains the operator norm. This distinction matters for the multi-column scalar seeds starting at N=5.

### Mathematical and implementation review

I verified from definitions and source that the polynomial uses symmetry labels alone, with fixed coefficient-selection rules. The independent grid construction and Clenshaw recurrence are mathematically consistent with the forward recurrence.

Both reorthogonalization passes before and after filtering are present. Replay independently reconstructs generator matrices and H actions, checks discarded directions, raw and filtered ranks, correction tolerances, basis hashes, and full-H and Galerkin residuals. The coefficient-generation routine is shared, with separate response verification.

I found no fitted energy input, reference-state leakage, selective reuse of previous outputs, or outcome-dependent root selection.

### Evidence checked

| Evidence | Result |
|---|---|
| Frozen source and plan hashes | 22/22 matched |
| Synthetic source hashes | 6/6 matched |
| Synthetic recorded stdout | `SYNTHETIC JOINT PASS 15 LONG DOUBLE BITS 63` |
| Input tar | All 13 members verified, including 9 content-addressed objects |
| Worker freeze pins | 4/4 independently reconstructed and matched |
| Trial/reference separation | Verified against actual archive contents |

**SHA-256**

- Manifest `268d2366a8f5f3b56febfae11e12edf5bd84f58f26edb7515cff7504bd602863`
- Input tar `7cf50481f69ea7fed0e1c23afeea6ad38fed15f73c262f8467943fa3a4c40df5`
- Synthetic record `cde491d19e4aeb50872d432aa308258d77e7e679aafdac2335959e42935f78f3`

The synthetic record contains stdout and source hashes but lacks the stdin launcher, exit status and independently authenticated runtime metadata. Its reported pass is consistent with the inspected tests. Those tests exercise artificial diagonal operators and both recurrences, leaving the full Krylov and replay workflow untested by this evidence.

Git access was restricted, so I relied on dispatcher branch verification. I performed only read-only source and checksum/structure inspection. No scientific execution, physical data inspection, decryption, remote access or writes occurred.

**Scope of clearance:** `fs1` source and input preflight only. No actual production outcome has been verified.

fs1 is retired after resource checks only. All block label errors including the initial orthonormal frame are now checked separately, and the signed review must bind ordered-spectrum replay at expansion and release. Trial and audit placement is fixed to avoid cross-architecture basis drift. No numerical outputs entered these changes.
