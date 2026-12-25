# Independent technical review of final assembly

**Preflight verdict — conditional pass.** I found no deterministic schema, header, arithmetic wiring, or source-inventory mismatch in the reviewed publication code. Final release approval remains pending.

### Blockers and risks

| Priority | Finding |
|---|---|
| Required | The N=8 receipt, approval and Cartan receipt must be committed before publication. `cartan.py` emits CSV hashes but does not create `cartan1.json`. |
| High | `verify_final.py:274–276,471–475` validates plotted coordinates and file signatures. An uncommitted final receipt leaves rendered PNG/PDF contents independently unauthenticated. |
| Medium | `final.py:154–155` applies a purely relative amplitude comparison, stricter near zero than `publish_tower.py:50–51`. This can block an otherwise approved merge. |
| Medium | `verify_final.py:411–415,429` checks adjacent-row flags but inherits slope and eligibility values from the approved response archive. Independent arithmetic verification depends on the component verifier. |
| Deployment | Final verification requires Python 3.10+ for `zip(strict=True)`. Figure generation requires the specified Windows CJK fonts. |

### Checks completed

- Matched all **30 source inventory entries** and **24 payload filenames**, plus `sources.json`.
- Matched 15 source and receipt SHA-256 pins against available technical evidence.
- Checked CSV headers, serialization, missing-value handling, Markdown AST structure, figure-coordinate definitions and all four response input mappings.
- Confirmed available CLI and retention receipt metadata and cross-referenced hashes.

Git access was restricted, so I relied on the dispatcher’s branch verification. I performed no writes, scientific execution, archive inspection or physical-data verification.

**Recommendation:** Retain the estimators unchanged. Require the pending approvals and independent authentication of the final rendered archive before release.

Require the combined Cartan receipt and the verified extension before aggregation. Retain the conservative amplitude check. The separate response verifier is responsible for adjacent-slope arithmetic. For publication run the independent reader before and after committing the receipt, then authenticate both renders separately. Use Python ≥ 3.10 and the indicated fonts for these release tools. The portable numerical solver is separate.
