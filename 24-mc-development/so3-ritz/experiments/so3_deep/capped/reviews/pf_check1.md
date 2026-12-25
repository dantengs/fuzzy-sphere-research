# Blinded independent review of pf_check1

**PASS — `pf1` and `pf_check1` are technically cleared for the gated publication review.** No blocking implementation defect, evidence mismatch, or evidence of result-driven feedback was found.

### Independent verification

| Check | Status |
|---|---|
| 26 frozen source hashes and preceding approval bindings | PASS |
| Native library SHA-256, without loading it | PASS |
| Both reconstructed source-package digests | PASS |
| All nine freeze and receipt hashes | PASS |
| All 24 planned size-sector-order combinations | PASS |
| Producer-to-verifier input bindings and execution order | PASS |
| Final stability check of 50 authorized files | PASS |

Production jobs `30400–30407` and comparison job `30494` have consistent completion records. Archive verification jobs are `30488` and `30495`.

### Mathematical and implementation review

- The cap restricts trial-direction generation. Both outer Hamiltonian insertions retain contributions outside the cap.
- The analytic seeds, fermionic signs, symmetry projection, angular quadrature and signed residual construction are consistent with the definitions.
- The independent reconstruction checks the retained generalized eigenproblem, normalization, residuals, missing roots and sensitivity reporting.
- I found no reference-spectrum input, fitted target, adaptive root substitution or feedback path into production.

### Limitations and release conditions

The two orbital summations share transition and projection code. The explicit many-body validator applies only to smaller sizes, despite `explicit` appearing in the common checklist. The reconstruction also shares the initial metric eigenspace calculation. These limitations should remain explicit in publication.

I relied on the dispatcher's branch verification because Git was restricted. I independently checked the supplied ciphertext hashes against reconstructed receipts, but did not open archives, decrypt outputs, reproduce physical results or execute scientific code. The separate authenticated publication checker remains necessary.

**Reviewed proof SHA-256**

`b1cd8613f1bccf105a1967f0fb74814f57fc69cccc49157005ee8b8f1cd2f3f1`

Blindness preserved. No files modified.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 888613d. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py capped pf1
PASS pf1 8 74ba604a8cb117d9138da9eec46ecd8a797b0a008e27a6ccd43e77681e63b39b f907cfb7af0fd8d77a608a5b5e82f9b40cbb4df3034c97e57746251ad6d46b56 b852caf81a55888885526fb2ae05829e4246f5c82e3f94788084c0e1af5d4214 {"pfa11sjt":{"ciphertext":"19f3564962d18d91cb695d9d799f1d6f7423a43765b243b7d0965480d283d53d","freeze":"83941f7cbeb3d7fd0ef26bdc239d225f65a048c204f6ed8d58d376ef195312ea","receipt":"34a4dcec49491ac3df52ebe0300b73568ba103753d81b195a425669b0ef76017"},"pfa12jt":{"ciphertext":"9ecd6dc6672fed9caa1ce59f20c974bf42b963cfbf5678ae9cd9ad80ed42c603","freeze":"d0d93a1fae49d17976fcf0217eff3b52e6e3aedc39c01e0eff4349572faa47bf","receipt":"9f9e54351bd099d066ff1ef2a93c7082811cd2d9f176bff1626c4dd8b8f7e450"},"pfa12s":{"ciphertext":"c6d924d930b0bbbf543a00a5ac905879de685feb04d9a3b7f7b75f976590e4fc","freeze":"7c272593ff2eba70ecc3b1adb4b064288c7b548f080f13f79402e25222648b5a","receipt":"028890f7326931a6e38de088678aeac1d2e0b06722046e53a686d9f42d331ec1"},"pfa9sjt":{"ciphertext":"5a3cd0368c7accc6badce850b70dae9477bd74d61c0970541d8ecfbad3088f9e","freeze":"a375ce8b645b4412fa3e7099032b78d6d61fcbd58e94a195d94c9a5d30cd2f8d","receipt":"a5cef32db6f89d06905f490aa4c14887b262c08e10188c443349a113b154928c"},"pfb11sjt":{"ciphertext":"926db10b9ef7f79dac1764230fa1ae65181ce01c6dee5c5cc79995143fd250e5","freeze":"6c11a3682b227edd45d6cbf4e3e3c392c83cfa56652fe7320a95b7a0c88ae140","receipt":"191db13920d0e87518fbd4753ad859d24b36559f9549bd143775015e7e8741bf"},"pfb12jt":{"ciphertext":"ee8c0c847d8efb45e53b7360db44fba95fbf78cbb8bd8ca9c79e3c19003b7881","freeze":"7b8dae96f7177ab78bbb9d2405b55252e5ba1ff498d29d7614917d0da82ba8ad","receipt":"d0d88cc8db5a6c89e6d17740b35e253f33a804d9e4f2e62e5bfa0f2d842d8b23"},"pfb12s":{"ciphertext":"95c701c797cdff3f535250552112a115b99201f27dae5c81c399674f3dcc1883","freeze":"a109e6cc5bc47564ae3701ba2d2b20148860ed57b1b96568a3b682c71d52ede4","receipt":"2d97639ee7a1a1f8b0457f27aa568bbf5401a04511b900f3523966fc5ef4ff09"},"pfb9sjt":{"ciphertext":"0ae1066f81d871fc46a8a4bc2e4b01389cc6b16d2934a5fa22a3fc3b6d568891","freeze":"3eeeb02504e209b3cae0752385ef7f89492cf1b5fdda05d2a0ef88d047516256","receipt":"bdb08b360f73e38a89f29b22664df6f26faec0306212c838030dc206d95d5995"}}
python -I -B -S experiments/so3_deep/verify_seals.py capped pf_check1
PASS pf_check1 1 24c1671bce6ad4329f505b9f056f25379b1cdd689332a529e2b10a1a9a3bf6b3 4c78ecc17847f4a85652ccf502813cb322f9952d60d41d720b855726fc96a9a5 49939c725b9791cd2035e5392e7d5c535e068933f1c25d7bd35af7da5394b099 {"pfverify":{"ciphertext":"9f0dd151240dc8565c069e40294812e3005634c2243abc673f7603042916e631","freeze":"f892e766118ec728282a0dd02c27565989dffe3d729bac0e45bcaa3c5abe64e4","receipt":"1a03b279a7b8147e430ca305b21fd6c30620b6be2ed6883deedc70e670d8bb16"}}
~~~
