# Independent preflight approval for the projected seed check

**PASS — clear fs3 for real-job submission at `ab68a0d`.** The fs2 blocking issue is resolved.

- **Seed verification.** `control_replay.py:76–82` independently normalizes every original seed column, rejects invalid norms, requires exactly three `Check.actions` outputs, and applies the strict Frobenius threshold `<1e-10` separately to L², C² and PH before accepting the initial frame. All three channels are covered.
- **Synthetic evidence.** All 6 source hashes and the independently reconstructed syn3 stdin digest matched. Recorded exit status was zero with empty stderr. The synthetic tests exercise the polynomial filters, without exercising the new seed check directly.
- **Frozen snapshot.** All 22 source/configuration hashes, 13 archive members, 9 content-addressed objects and 4 independently reconstructed worker freeze digests matched. Trial/reference separation and empty external input mappings were confirmed.
- **Integrity.** No evidence of MC leakage, supplied physical outcomes, reference injection into trial workers, or outcome-dependent selection was found in the reviewed code and inputs.

**Verified SHA-256 digests**

| Evidence | Digest |
|---|---|
| Manifest | `57cc1bcf34468550a7dcc41e956ff3ffa63d70c138284f9edcc4eec3e27aa1fb` |
| Input tar | `acc11c2325a83c5ae56444fc629795217b32f4506a0772703c272813154fb426` |
| syn3 | `8bba8ac0355a9877019f3b51d7bde98d4b2138bca474ed28c701cd500f69f105` |

Git access was restricted, so branch verification relies on the dispatcher. Runtime authenticity remains independently unconfirmed. No scientific execution, physical-data inspection, remote operations or writes occurred. Independent sealed-output review remains required after fs3.
