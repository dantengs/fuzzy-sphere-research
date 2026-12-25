# Independent source review for the two supplementary exports

**Blind source review completed. Release verification remains pending.** I inspected the authorized source files only. I did not access scratch, physical results, prior reports, or run any calculations. Git commands were restricted, so I relied on the dispatcher's branch verification.

### Findings

- **Boundary gate enforcement.** `nested_gate.py` is called during publication. The standard `campaign.py` and `lifecycle.py` build and submission paths do not enforce it. A valid final certificate cannot establish that the supplementary review preceded expansion.
- **Measurement authentication.** The paired publication contains authenticated measurement digests in producer and audit JSON. The sealed NPZ bytes are unavailable to an offline release verifier. Their independent byte authentication remains the responsibility of the sealed verification stage.
- **Readout provenance.** The publisher reads some evidence before calculating its source hashes. The verifier below independently compares archived evidence against committed bytes, closing that consistency gap.
- **Pending receipts.** A pending receipt provides internal consistency checks without an immutable Git anchor for the ZIP itself. Committed mode requires that additional anchor.

The contributed standalone verifier now additionally checks that the supplemental comparison and checker were committed before freezing each later boundary stage. The paired branch binds the revised artificial matrix tests, Slurm evidence and separate review. These are independent hash and coverage checks only. Table arithmetic receives an additional check.
