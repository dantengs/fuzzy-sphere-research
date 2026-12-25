# Independent first review before the ordered-spectrum replay

**Technical integrity passed. I recommend holding unconditional clearance for the next group pending one blinded verification.**

### Checks completed

- All 19 frozen source and configuration files matched their recorded SHA-256 hashes.
- Both input archives matched the frozen plan byte-for-byte, including their complete membership.
- Both sealed archives passed checksum, membership, duplicate-path, receipt, freeze and ciphertext integrity checks.
- All five job records matched their submission IDs, completion states and proof receipts. The audit started after all four producers completed.
- The four quadrupole replay records matched the original and unaffected hashes, current output hashes and recorded vector hashes.
- Independent source review confirmed the separate Hamiltonian implementations, corrected full quadrupole construction, Krylov replay, symmetry checks and strict probe eligibility checks.

### Finding requiring resolution

`so3_deep/validation/assess.py:85–90` compares the replica against energies **after** rotation within clusters. `independent.py:210–218` does not guarantee that these energies retain their original ordering. The optional diagnostic uses the same approach.

The frozen protocol requires ordered-spectrum coverage. I recommend a sealed comparison using the retained `pre_rotation` spectrum and replica before clearance. This finding establishes a verification gap without establishing any discrepancy in the actual outcomes.

A secondary integrity risk is that `campaign.py:82–94` does not directly bind `proofs/quadrupoles.json` to the next-stage approval. Its current evidence passed my consistency checks.

### Evidence

| Artifact | SHA-256 |
|---|---|
| cs9 sealed archive | `a26d7408e5a4e1916d50941fc8108d5b95ca17332c1f6bef633c5ac7cc03e280` |
| cs_check9 sealed archive | `40e702f13adecd951b3fb587cae8ea04c8ac5df3e4e36daf870d604512907793` |
| Audit proof | `6c158e126848c4eb44be11058876775ecf5b31ea88ae6da59a7bfcfcc324b1f8` |
| Quadrupole proof | `c5567a4ddb7e30cdfe0aed67fdf9f39f363f1d8582eb7696eef25721425440cc` |

**Scope limitation:** Git queries were restricted, so I relied on dispatcher branch verification. I independently checked the local sealed evidence and reviewed the raw-state verification implementation. Remote authentication and numerical residual verification remain attributable to the sealed audit job and dispatcher. I did not decrypt, execute scientific code, access physical results or write files. No evidence of fabrication or cross-feeding was identified within the reviewed scope.
