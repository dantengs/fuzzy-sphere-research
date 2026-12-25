# Follow-up review before table export

**Verdict — Conditional approval of the revised design. Hold export pending complete evidence and one remaining numerical verification issue.**

### Follow-up on the six findings

1. **Arithmetic precision — Resolved.** Trial and population ratios now follow the same 64-bit significand convention, with independent rational reconstruction. Standardized offsets require resolved rows and, for primary estimates, replica acceptance.

2. **Statistical classifications — Partially resolved.** Low-signal, bias, Fieller and replica decisions preserve authenticated classifications and allow bounded rational discrepancies. Replica replay correctly accommodates last-bit differences in `hypot`.

   **Remaining issue:** `verify_paired_tables.py:274–288` checks each Fieller endpoint using a relative polynomial residual. The producer (`joint.py:126–128`) constructs endpoints through center ± radius. When the quadratic coefficient approaches zero, cancellation can significantly degrade the smaller endpoint even when the production classification is correct. The upstream independent checker explicitly allows error proportional to the center and radius. The table verifier can therefore reject an otherwise legitimate authenticated row. Include a conditioning-aware endpoint allowance or independently reproduce the declared floating-point operations.

3. **Missing roots — Resolved.** Available full-ensemble energies and differences survive incomplete tuples. Unsupported ratios, joint uncertainties and primary reports remain blank. Deletion exports preserve the original worker representation.

4. **Boundary nesting — Resolved by explicit qualification.** The cumulative parent comparison remains an intentionally stronger release requirement. It agrees with the supplementary gate and is documented.

5. **Effect conditioning — Resolved.** Exact rational identities and separately scaled floating-point checks address the former fixed absolute tolerance.

6. **Authentication — Design resolved.** Both table verifiers require the independently authenticated archive digest. Runtime evidence is tied to the reviewed proof, script, job identities and precision metadata. Per-job mantissa validation occurs in `verify_extra.py:366–371`.

### Release readiness

The inspected worktree still lacks required evidence for paired `qd_check1`, `qe_check1`, `qf_check1`, boundary `zf_check1`, and the boundary `ze_check1` approval JSON. The exporter should remain blocked until these are available.

I found no additional concrete CSV schema mismatch.

**Scope:** Blind, read-only source and technical-record review. No numerical execution, real-data verification, decryption, scratch access or modifications. Branch confirmation relies on the dispatcher. Independent hash recomputation was unavailable because the sandbox could not launch Python and the escalation request failed.


## Endpoint check

The additional bound now propagates cancellation at center ± radius with |center| + radius equal to the larger absolute endpoint. It is only used for the endpoint residual. The separate rational width, sum, classification, frozen cluster replay and digest checks remain in place. The paired and boundary releases are still conditional on the full set of approvals and raw-data verification at export.
