# Blinded independent review of pd_check1

**PASS — clearance to proceed to `pe1`.** No blocking implementation or integrity defect found in `pd1` and `pd_check1`. Publication clearance remains pending.

### Independent verification

| Check | Status |
|---|---|
| All 32 pinned text files | PASS |
| Native library SHA-256 | PASS |
| Both reconstructed source archive digests | PASS |
| Four independently reconstructed freeze and receipt hashes | PASS |
| Manifest, scheduler and comparison input bindings | PASS |
| Analytic seeds, symmetry projection and full-H residual construction | PASS |
| Independent explicit geometry and reconstruction logic | PASS |

Production jobs `30314–30316` completed before comparison job `30329` started. Archive verification identifiers were `30317` and `30330`.

I found no reference-state injection, outcome-dependent selection, fitted targets or feedback into the trial workers.

### Limitations and risks

- Both orbital summation paths share native transition and projection code. The explicit validator supplies independent coverage for this group.
- Reconstruction shares NumPy’s metric eigenvector calculation with the primary solver, although it independently checks the metric spectrum and solves the retained generalized eigenproblem.
- Sensitivity flags cover ranks, energies, signed residuals and ratios. Individual gap changes lack separate sensitivity flags.

**Verified proof SHA-256**

`c78e75f60bb17f672bc2d3051cad7065220f35c815dfd2ebead7166b044f45ae`

I relied on the dispatcher’s branch verification and supplied full ciphertext archive checks. I independently reproduced their receipt bindings. Raw numerical outcomes and authenticated plaintext remain unverified by me under the blindness restrictions.

No scientific code executed, files modified, archives opened or physical outcomes accessed.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 6db52b7. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py capped pd1
PASS pd1 3 26512a7d73cc16bf60a13a8cc8d0dd8fe7b56c964f526cf284c0c8839dd77ad2 4886eb5159d65fbea068d16e638ee4404e2786d6bce80c74fad5096eab9571ef f3ba569b57544da8e4ef86180766858e9f85877f8f82ef47c840b719ddcc9039 {"pda5sjt":{"ciphertext":"a5c57ca87a71c85ea3654d021dd05ec3f51822b7e197cc4253e86ad574da05b6","freeze":"5207c49ec3eee498a67de86fbe939b35731e2b6c14d34cfc46941117a4840749","receipt":"3a7442de68d3f64cb35f882634aa644d186b76d183a6448c55ace97420eda757"},"pdb5sjt":{"ciphertext":"9238b5a80de83ed6b90cce7f06d960e550aaea040ec7f1809f2f322e011872bc","freeze":"984bd4ded5c5b34f57234f41359502416f730b686dd3ab3db2f93ece02b3b799","receipt":"e38932365d87d0ff4ffff53207a04a8f29bc439aa90b71a03a95856cd7b0806e"},"pde":{"ciphertext":"27340d7d74b317c679727aca0423954e34a68e4aff5bfce4186eb33ff71863e8","freeze":"999743f103719ab983990f2e6c05e072cbeaef3d9278af74aaa3793cab8d1be7","receipt":"d741a2fc07b75d1db16c978fb3243bce450b275f26cd8bba9527b4130928a13c"}}
python -I -B -S experiments/so3_deep/verify_seals.py capped pd_check1
PASS pd_check1 1 3b209e4ccec6959084a99c800757894bfc9280aaa82304e4aa163053acd12537 033f2d2830e09a00262b546a03b81db525a5a6eba32fdfc2c00331da617d7532 b7855f09de2a7b9e3c8879b0958a1207ee316193fb80652c576f6f3ffaaa76f6 {"pdverify":{"ciphertext":"882fd60c09382e8f3e5ad1f0187cd6c961ea946b896dba77312d4254aa240f9d","freeze":"315490e569c8cc573e93e062e6941804cb749dd3c73fdfebf276d74ce054f408","receipt":"e45c6dfa8e99fa1a3150fb4ef20fef47ced65ace9f4712cb4b7dc2d608b91544"}}
~~~
