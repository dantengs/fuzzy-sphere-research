# Independent post-test review of ic_check1

## Independent blind review — `ic1` and `ic_check1`

**Verdict: PASS for proceeding to controlled release checks, conditional on independent dispatcher authentication. Publication is not yet cleared.**

### Scientific and statistical review

- The trial and reference implementations independently construct the prescribed Hamiltonian, fermionic signs, basis ordering and symmetry sectors. The reference uses Casimir projectors and complete symmetry-resolved diagonalization.
- The frozen trial uses analytical seeds, fixed Krylov depths, predetermined random streams and stratified inverse-probability weighting. I found no reference-energy inputs, eigenvector injection, outcome-dependent tuning or selective reporting mechanism.
- `ischeck.py` independently reconstructs sampling probabilities, draws, matrix blocks, generalized eigenvalues, paired deletions, covariance, bias and warning conditions. It checks the deterministic trial-space variational bounds.
- `penalty.py` provides a mathematically sound supplementary sector-selection check using independently reconstructed symmetry operators and a norm-bounded penalty. It shares the producer Hamiltonian, so its independence is limited to the symmetry reconstruction and spectral selection.
- `publish.py` and `verify_table.py` cover all 54 planned comparison rows and 1,536 jackknife deletions, including sampling differences, truncation differences, total differences and warnings.

The benchmark supports finite-system estimator validation. It cannot establish statistical coverage, computational advantage, or primary-operator identification.

### Evidence verified

I independently recomputed SHA-256 and confirmed:

- Both input archives, sealed archives, manifests and campaign records.
- All 34 archive members, including three reconstructed job freezes, ciphertext hashes, receipts and verification markers.
- All 20 main source pins and three supplementary source pins.
- The exact reconstructed supplementary penalty payload digest.
- Distinct producer and audit jobs, their recorded completion states, and the audit’s authenticated producer links.

The independently calculated proof digests are:

| Evidence | SHA-256 |
|---|---|
| Main proof | `6607457dfa8b7209a31c7154abdafedbb31bb86c3dcb7679f7d690fc578d2ed0` |
| Penalty proof | `8e4b1aeebfbb12401bb2a1e0c6bb55812f12da368368780a6e25dd6685404bb0` |

### Remaining release conditions

1. The dispatcher must independently authenticate these digests against retained trusted records and Git revisions. Local hash consistency alone cannot establish execution provenance. The penalty reader’s recorded success particularly requires authentication because publication does not reconstruct its payload.
2. The required `reviews/ic_check1.md` and `reviews/ic_check1.json` are absent. The approval must bind both proofs before export.
3. Require successful live authentication and independent publication-table readback before final acceptance.

Git access was unavailable, so I relied on the dispatcher's branch confirmation. I performed no numerical execution, decryption, network access or writes. Actual scientific values remain unexamined and blind.

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional independent penalty ED evidence (`penalty_ic_check1.json`) has SHA-256 8e4b1aeebfbb12401bb2a1e0c6bb55812f12da368368780a6e25dd6685404bb0. The dispatcher also reauthenticated the identical penalty payload on Slurm.

~~~text
PASS penalty independent reauthentication 31292 c60ebfc7f62b64e48d9e5a1a83a15c93f3c9b7a4adfc829747eb16424e6ef8d4

PASS ic1 2 2668801f41426814a8d8724c56b1aaec88e26327d5d3224e7280dce396caeb80 745e51c7c382bd380adbb836d9ef3b6d18690e61ea9658f6782a698b6118f823 09aa0451c8407e01111ccd0651e84c3859c8dc4d45dfdfc4a163e146c78048dd {"icr1":{"ciphertext":"6097d17bba44cdcb399c9e062d7d9deb9c1f39b4ac4d6b4610fd89c8dfcbca66","freeze":"2568df377c5eba37f385bd45d8219b09a745c8023296c827931c940ad0b27afd","receipt":"3e5286124409e75b4e7678153524353f6dd9c5def0da50ee7636d5ed212ce5f8"},"ics1":{"ciphertext":"fd895ea31b32ee54aeca6cb79cfbd443ce91cfe7fb46809e574348ba317c0575","freeze":"3f7dea787bc66c62386785374d7c312bc576f97e9565e653dc948cacfe6a0c45","receipt":"c786e3d9112df7a1dda5ecd59f621577d0187378f40e464a6c40661524a2d0de"}}
ARCHIVE 09aa0451c8407e01111ccd0651e84c3859c8dc4d45dfdfc4a163e146c78048dd
PASS ic_check1 1 1518f909337d8099a443387f889a5fc06a0a01b27a2c6053a89b45d9b559df76 afe05a68c91ada87b55b3c1bfcbda02758c53f26a235e4033d3f005d9f0a63d8 337fea2307128db28e4490835d9d33a8c9e58213beb961676d0b37b36a3d8ff9 {"icverify":{"ciphertext":"b501b620313019cc29b44a52d2787a7879dae64eaae6be950fe24a0496acb123","freeze":"541d0651ea4f9174cac918eef8211b876ad1748635e3c60f2e057b6a7dd55fcc","receipt":"b11cee1ca0be9861d0189af42e4fd9b7a4f19e883fff78ff3019bfb0429bdc27"}}
ARCHIVE 337fea2307128db28e4490835d9d33a8c9e58213beb961676d0b37b36a3d8ff9
~~~
