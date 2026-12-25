# Blinded independent review of bs_check4

**bs wave verdict — CLEAR for the blinded technical review**, subject to the authentication limitations below. I found no blocking mathematical or implementation defect affecting this wave.

### Evidence verification

| Check | Result |
|---|---|
| Working source SHA-256 | 42/42 matched |
| Distributed ZIP | All 21 members, CRCs and SHA-256 matched |
| bs4 input and sealed archives | 26 and 23 members verified |
| bs_check4 input and sealed archives | 10 and 7 members verified |
| Job freezes, receipts and ciphertext hashes | 6/6 matched |
| Replay against bs3 | All five authenticated output digests matched |
| Reconstructed audit digest | Exact match, including `roundoff` |

Jobs 29673–29677 and 29679 have consistent completion records. Failed audit 29653 remains separately recorded.

### Mathematical review

- The corrected contraction evaluates the binary64 defect coordinates as exact fractions against the original rational Gram matrix. It enforces **\(0\leq d^\mathsf{T}Gd<10^{-18}\)** without relaxing the threshold.
- Exact Gram–Schmidt rejects negative pivots and checks null directions against both matrices. The independent audit additionally checks metric spectra, structural ranks and conditioning.
- The explicit determinant construction, alternate trace, symmetry identities, independent J/T verification, projected residuals, clustered weights and predetermined root selection are consistent with the frozen plan.
- I found no evidence of embedded reference spectra, outcome-dependent root selection or unauthorized numerical inputs.

### Nonblocking findings

1. repeat.py (`repeat.py#L44`) records whether cancellation was reproduced but does not require that condition before exiting successfully. The present proof records `roundoff = 18`, and the replay flag is true.
2. campaign.py (`campaign.py#L99`) does not directly bind the replay script, replay evidence or failed-audit receipt into its approval gate. Those records should be explicitly bound in the review approval.
3. The independent audit's full-matrix positivity check uses floating-point tolerance. Exact positivity support comes from the solver’s rational elimination and the independent determinant construction.

### Evidence digests

| Evidence | SHA-256 |
|---|---|
| Reconstructed audit | `53c40337f65d179c704577b55ca1dc3b593adcb3528654cab62d015530272662` |
| bs_check4 proof | `ffc704f1b50a1e906fd3cad44304f833ab99fa98dc72c06a6c9e5779e2b0edd4` |
| Replay proof | `24a43479d05e5efaae90077f494773773d97f81b9287eeac1d11dc9a68d325b5` |

**Scope limitation.** I independently verified the actual local archive bytes and technical evidence. I relied on dispatcher authentication for encrypted plaintext, runtime records and the bs3 replay. I did not independently decrypt or numerically reproduce the spectral checks. Git was restricted, so I used the dispatcher’s branch verification and confirmed the designated worktree’s source hashes.

No scientific code was executed, no physical results were accessed, and no files were modified. Blindness was preserved.

## Additional evidence bound to this approval

Before approval the dispatcher required the authenticated five-way byte match, identical jobs, the exact check and a true double_cancellation_reproduced flag. The following files under experiments/so3_deep are pinned by the digest of this review.

- `repeat.py` `289749a92703eff6105b13828b02095fdcf4f2abab99e2f7c098e937ea7aac82`
- `proofs/repeat.json` `24a43479d05e5efaae90077f494773773d97f81b9287eeac1d11dc9a68d325b5`
- `failures/bs_check3.json` `d561d1ec9b8c4cd34a400427f378d279f60a38cf825af84f1e2fa31460542dee`
- `failures/bs_check3_review.md` `349f399f0b255c4308e44351710b1d3372c5aa58e4369a96bdeb7cb18c1938b8`
- `records/bs3.json` `c6c9bc4343e9e499d0cf16e694cfdf76d81aeb82baedfe7e0701ff6e5dc58b1c`
- `proofs/bs_check4.json` `ffc704f1b50a1e906fd3cad44304f833ab99fa98dc72c06a6c9e5779e2b0edd4`
