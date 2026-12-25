# Blinded independent review of span_check1

**Verdict — PASS for `span1` and `span_check1` under the frozen protocol.** No blocking defect found for scalar publication within this review’s scope.

- Independently verified all four archive hashes, exact archive membership, 33 whitelisted source hashes, frozen case bytes, ciphertext receipts and job bindings.
- Confirmed workers 29569–29572 and audit 29603 completed successfully. All predeclared sizes were included, with no evidence of substitution or postselection.
- Confirmed separate solver and validation snapshots with no numerical input data, MC or ED execution.
- Reconstructed the technical audit receipt SHA-256 successfully.
- Confirmed the corrected scalar publisher and verifier agree on manifest membership. The synthetic fixture and plot-checker pins match.

**Qualification.** Independent scalar verification covers all 26 span sizes. Independent full-channel moment verification covers N=17. At the other six full-channel sizes, J and T receive consistency and reconstruction checks without an independent determination of every moment. Do not claim universal independent verification of those channels.

**Evidence SHA-256**

| Evidence | Digest |
|---|---|
| Span sealed archive | `160ecdd403e33390d7935e390d010cacbdb1d2042f26dde091de164c79324b51` |
| Audit sealed archive | `288d18612373b6e68c6aa5d1bad8f0fd81ad7cb03649dc495bf424463325bf60` |
| Audit proof file | `84b669cef5251efe2684172270a69ce2b2be1767c40d323e574c24179e1057ab` |

**Blind attestation.** No inherited physical hints, plaintext outcomes, decryption, scientific execution, remote access or writes. I relied on dispatcher verification for Git ancestry and remote authentication. Direct plaintext verification, undisclosed attempts outside the authorized stages and renderer implementation remain outside this review.
