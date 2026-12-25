# Blinded independent review of vc_check2

## Blind technical audit — PASS

**I clear `vc2` and `vc_check2` for progression to `vd1`, subject to the existing approval and live verification gate.** Release clearance remains pending.

### Evidence independently verified

| Check | Status |
|---|---|
| All 31 frozen response source and configuration hashes | PASS |
| Both response manifests, reconstructed independently | PASS |
| All four worker freezes and ciphertext-bound receipts | PASS |
| All five comparison input bindings | PASS |
| Approved `pc1` and `pc_check1` manifests and freezes, reconstructed independently | PASS |
| Reconstructed comparison source archive digests for both campaigns | PASS |
| Scheduler metadata, job ordering and receipt consistency | PASS |

The measurement jobs were `30421`, `30422`, `30423`. Comparison job `30427` started after all three completed. Archive verification jobs were `30424` and `30428`.

**Response proof SHA-256**

`41d5cb8abaf10160675adb0c2211523816db44c35bd9a996658d06aae527e0f1`

### Mathematical and implementation review

I found no blocking defect or evidence of target fitting, reference feedback, selective root substitution or concealed truncation.

- The analytic seeds, capped recurrence and subsequent symmetry projection agree with the declared construction.
- The direct contact second moment includes transitions outside the recurrence cap. The density route preserves excitation support and retains the mixed insertion with the correct orientation.
- The explicit validator uses separate determinant coordinates, CAR signs, Casimir projection and unrestricted operator actions.
- Full-space signed residuals, connected subtraction, degeneracy handling and metric thresholds follow the frozen rules.
- The revised transformed-pencil verifier checks every retained root, monotonicity and exact agreement of the reported prefixes.

### Remaining limitations

1. **Mixed-matrix coverage.** small.py (`small.py#L254`) exports the combined contact moments. Consequently, the independent comparison constrains the symmetric combination of the mixed matrix, while its antisymmetric component lacks a separate elementwise comparison. This is nonblocking for the declared contact observables.
2. **Explicit precision.** The auxiliary explicit output is serialized in binary64. The streamed outputs retain high and low components. This distinction should remain explicit in publication.
3. **Evidence boundary.** I used the dispatcher-supplied ciphertext digests and archive verification evidence. I independently reconstructed their receipt bindings. I did not open archives, inspect binaries, decrypt outputs or independently observe physical values. The authenticated numerical replay is supported by the recorded proof and reviewed code.

Git access was restricted, so I relied on the dispatcher's branch verification. No scientific code was executed, no files were written, and blindness was preserved.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 888613d. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py response vc2
PASS vc2 3 1e2aae5b5e24453f04ba3204648dea95da1cf78dd814ed34625e80614ff487c8 84cf6b4cabc9a0e4deab88c9ba5446d3e53df73c92fdeff027de78d2e98ac0d9 ff36b057c9f39ff9ace47222053b0ce31b59144cc1d2b03465a9be16c9197b3f {"vca3":{"ciphertext":"958b69c0c5232bbda8b99073c30ba9fe0572ae818807ea542c6a9d2fc380ed14","freeze":"c802a268e4a6fcd767dbc91e11e7ad2309551d78301de06a7e9be1e860018cef","receipt":"60f7faee24c93931ff1895daadf33867d95adea07e5f981efd39af7d14d71560"},"vcb3":{"ciphertext":"187dc43bff130ad9e199acf26afcf076e9e817256feb3141af54bd00b847782b","freeze":"16ed06085bd3a06ed521e754f907bfeb8fd3b73bcdc75bf438ae0f6491bb0392","receipt":"c738d4517efae0f72ae14da5c5376dfa1a91c0e8467b88ef5d13333aa4bbef5d"},"vce":{"ciphertext":"8be6ff4d35c7074ad41a84bd68e7b93d602bab343084b99e8512d4f68e93895b","freeze":"132868102c6352185c696a4c9aa7d13569f70b92c057eb9a40b28c194006d5c8","receipt":"9ebbfe64251191fb8e3e55322339e99d2ea147f9efb42a7a218d1e297a0e9d53"}}
python -I -B -S experiments/so3_deep/verify_seals.py response vc_check2
PASS vc_check2 1 0adcddc60168282c9d8aa100f31ab91148fd79e257ccbb38e8a2af018fe0d697 cdab0f1f3865bb509b90cb3609752f88ed00405f828add099a318868c8affd85 447c2eb658cb5116d23302719bb741d1067cbba8a125594ec1813ee35990e8d9 {"vcverify":{"ciphertext":"9dd6b2c8b930133551ac424149e1e3b7ec96223bdc7a56d18fe19ff4c0c3eb96","freeze":"5b853f1d8bbec67deda7eae79d01c27d892b926c148f0d0c0c451ce6fda9e101","receipt":"cef59f983e41450a18974254f61d63cbd4358cc36ca309781b5519f89d86e46e"}}
~~~
