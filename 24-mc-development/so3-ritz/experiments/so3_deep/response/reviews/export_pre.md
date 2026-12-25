# Pre-publication review of contact result extraction

**Verdict — HOLD for release.** I found no unconditional schema, shape, ordering, or CSV incompatibility in the reviewed publisher and validator. There are missing prerequisites and several validation weaknesses to address before release.

### Findings

| Severity | Finding | Suggested fix |
|---|---|---|
| Blocker | The current worktree lacks `response/reviews/vc_check2.json` and the final capped group's records, proof and approval. Both release paths require these. | Complete the independent approvals and preserve the existing gates. |
| High | `verify_release.py:250–254` checks the complete transformed spectrum for length, finiteness and ordering, but checks monotonicity only for the calibration prefix. | Require independent authenticated replay of every retained root for release certification. |
| High | `verify_release.py:218–235` determines vacuum clustering from stored root energies. `observe.py:83–94` and `independent.py:181–191` use the independently reconstructed spectrum. Near the threshold, these can disagree. The release validator also trusts the reported cluster multiplicity. | Reconstruct the complete original spectrum and derive cluster boundaries independently. |
| Medium | `verify_release.py:202–237` applies exact flag decisions to Decimal reconstructions, while the sealed implementation uses extended-precision contractions and rounded amplitudes. Boundary cases can produce false rejection. | Replay the specified rounding sequence for discrete decisions and retain Decimal checks for independent numerical agreement. |
| Medium | `publish_response.py:164` accepts multiple response tickets, while `verify_release.py:48,285` supports only `response1`. | Restrict both to the same ticket policy. |
| Medium | `verify_release.py:141–142` accepts the capped manifest's own source-key inventory and does not reject extra files in the extracted response directory. | Pin the expected capped source inventory and require exact extracted-directory membership. |

### Compatibility checks

- The corrected full-spectrum requirement **is implemented in the sealed comparison** at `independent.py:109–118`, including every retained root and exact prefix agreement. The release validator currently relies on those approved checks for the higher roots.
- Publisher and validator agree on worker schemas, matrix shapes, high/low fields, anchor mappings, cut and depth ordering, derived CSV headers and row coverage.
- Sensitivity comparisons use the same baseline and threshold. The adjacent-size slope formulas, eligibility flags, missing-value handling and selection of the primary report rows agree.
- I found no evidence of selective root substitution, omitted planned configurations, or reference-spectrum injection in the reviewed source.
- The local validator requires Python 3.10 or newer because it uses `zip(strict=True)`.

### Independently verified technical evidence

All 31 response source pins matched `vc_check2`. The three available capped proof groups matched their 26 source pins, record hashes and approval bindings. The four response job records matched their proof receipts and technical completion metadata.

| Reviewed file | SHA-256 |
|---|---|
| `verify_release.py` | `7afc76c0ee9b98a951295398a4e3590322b96638a18fcfa55f70660005d35597` |
| `publish_response.py` | `5bd74e6cc5e5d49522facbfe5c59e4a8fbae7a980a53ccdde31e960330364226` |
| `proofs/vc_check2.json` | `41d5cb8abaf10160675adb0c2211523816db44c35bd9a996658d06aae527e0f1` |

**Scope limitation.** Git access was restricted, so branch verification relied on the dispatcher. I independently hashed the working files. No archives, physical values, logs or prior results were opened. No scientific code was executed and no files were changed.

尚未进行真实数据核验。 Raw-outcome verification remains outstanding under the explicit archive-access restriction.

This review concerns the publication layer, in advance of most runs. All publication gates remain mandatory. It does not report or certify any physical outcome.
