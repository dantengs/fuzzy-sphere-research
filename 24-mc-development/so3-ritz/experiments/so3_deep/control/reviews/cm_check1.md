# Blinded independent review of cm_check1

**CM technical review — CLEAR to proceed to the next blinded group**, relying on the dispatcher’s live verification of sealed outcomes.

| Check | Status |
|---|---|
| Frozen plan and 19 source-file hashes | PASS |
| Four archive SHA-256 digests | PASS |
| Input archive memberships and exact payloads | PASS |
| Sealed archive memberships and ciphertext receipts | PASS |
| Five reconstructed freeze records | PASS |
| Job identities, completion and execution chronology | PASS |
| Independent audit and ordered-replay receipt bindings | PASS |

The reviewed jobs are `29857–29860` and `29863`.

### Independent source review

I checked the determinant enumeration, fermionic signs, two Hamiltonian constructions, symmetry generators, Krylov replay, quadrupole definitions, residual checks, cluster handling and independent spectrum comparison. I found no blocking implementation defect or evidence of answer injection.

### Integrity limitations

- The ordered-replay receipt matches the checker and proof. Its live execution remains dispatcher-attested. The campaign gate itself does not enforce this additional replay, although the publication entry point does.
- Krylov reconstruction shares the producer’s seed implementation. Independent operator applications and archived-state checks provide additional protection.
- Git access was restricted, so I relied on the dispatcher’s branch verification.

**Evidence fingerprints**

- Audit proof SHA-256 `86bb96f09435f27066194285eedbc13eaa4f70411362ddc460234fe5990b11cc`
- Ordered replay SHA-256 `9f50e402188bd26622b0d4d7ac3a93ddbedee5ae78f4a80d0dbfbb875307b77b`

I performed no decryption, scientific execution, remote operations or writes. Raw numerical verification remains attributable to the sealed audit job. This clearance covers engineering integrity and progression under the frozen protocol, without certifying or disclosing any physical outcome.

The authenticated pre-rotation spectrum replay passed. Its ordered scan, sorted and original post-rotation scans give identical counts and coverage decisions for the main and all reported optional comparisons. Supplement SHA-256 9f50e402188bd26622b0d4d7ac3a93ddbedee5ae78f4a80d0dbfbb875307b77b binds the recorded checks and the source of the supplemental reader.
