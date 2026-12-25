# Blinded independent review of fx_check2

## Blind audit verdict — CONDITIONAL PASS

**`fx2` and `fx_check2` are cleared for the next controlled publication-verification step.** Final release remains conditional on independent verification of the published raw evidence and the supplementary whole-cluster check.

Blindness was maintained throughout. I encountered no MC or ED physical outcomes.

### Evidence independently verified

| Check | Result |
|---|---|
| All 32 frozen source and protocol hashes | PASS |
| Both manifest hashes and reconstructed input archive hashes | PASS |
| Three independently reconstructed freeze hashes | PASS |
| Three receipt hashes reconstructed using supplied ciphertext digests | PASS |
| Producer-to-verifier input bindings | PASS |
| Predecessor approval and ordered-replay bindings | PASS |
| Technical metadata consistency | PASS |

| Job | Slurm ID | Recorded elapsed | Status |
|---|---:|---:|---|
| `fxr8` | 30209 | 00:26:19 | COMPLETED |
| `fxt8` | 30210 | 01:09:04 | COMPLETED |
| `fxverify` | 30644 | 03:27:01 | COMPLETED |

All recorded exit codes were `0:0`. The verifier started after both producers finished. Trial and verifier used the prescribed common node.

**Approval evidence SHA-256**

- Proof — `315dc584dd0d8d2c0322411c6322e9669137d5367eebd2d59ff943ca474415ed`
- Ordered replay — `177660049c94875fedf24b7c1d27765ef283d033e0d8d667abf059e4a65f006e`

### Findings and residual risks

1. **No blocking implementation defect identified.** The independent operator constructions, symmetry filtering, Krylov reconstruction, archived-state checks, replica coverage and fixed selection rules are consistent with the reviewed protocol. I found no evidence of reference leakage, outcome-dependent tuning or selective replacement.
2. **Optional dipole diagnostic requires separate clearance.** [assess.py](../../../../../../04-so3-ritz/20261215-ising/so3_deep/validation/assess.py#L115) checks labels against the lower candidate boundary. [check_edges.py](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/check_edges.py#L49) supplies the stronger whole-cluster check. The publication verifier does not execute this supplementary check automatically.
3. **Resource accounting warrants qualification.** All records report two allocated CPUs and one CPU per task. The source enforces single-thread execution. The available metadata cannot independently establish physical-core occupancy.
4. **Integrity has a trust boundary.** Same-account encryption and unsigned receipts limit protection against deliberate privileged alteration. No evidence of such alteration was found.

### Verification limits

I reconstructed expected input archive hashes without opening either archive. The full ciphertext scans were dispatcher-supplied evidence, which I cross-checked against local receipts. Git access was restricted, so I relied on the dispatcher's branch verification.

**Independent raw numerical verification remains outstanding.** I performed no decryption, scientific execution, physical-data inspection, network operations or writes. This verdict certifies the reviewed technical evidence only.

The authenticated pre-rotation spectrum replay passed. Its ordered scan, sorted and original post-rotation scans give identical counts and coverage decisions for the main and all reported optional comparisons. Supplement SHA-256 177660049c94875fedf24b7c1d27765ef283d033e0d8d667abf059e4a65f006e binds the recorded checks and the source of the supplemental reader.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 888613d. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py extension fx2
PASS fx2 2 aed248f6db8b8cc225a4b90c0bc4b2afff47c1b49ffc7beae51381cc3d9396f2 4146bcf0af8a603ed37213466d85b40b0a62a7d08dc8fc96247a7482b3b872a9 77a1f017b0431786da808bcfca16b286fcfd6f44e9b58af8b605b4ea00419671 {"fxr8":{"ciphertext":"4a905375dcb25c7cf9e947a4e9cbf17beba3d2f3e54ad9f3038053d1573cee75","freeze":"47a1365c551c40b2ea6eff8d6cf4c1e855f8b2510625bdf1985a1473c599c5e2","receipt":"7a5ec7599c0d77209cf91ddd91f9bbc7ae5ab596310aebf1d6868c6a2e327e8a"},"fxt8":{"ciphertext":"f8e66c945046729461382bada686111fd9aedf79db12bdda56d8180eb8b951a7","freeze":"c6206fa1918b64cf22fafe7959e5e3341ab2ea80c58440ab054ffed4ed0b261e","receipt":"d8ce40f922741292ace0835a6e94dd30028127a01256503a27535b597330840f"}}
python -I -B -S experiments/so3_deep/verify_seals.py extension fx_check2
PASS fx_check2 1 bc9dc02bd314a41894db463a315bfc857d32db864d1f2cc385b30125de928919 372ffe5e1e49974be2d369df91d8dbbd45ba84502d1b78cb4371867135464804 c7179867bc49a0315c8b5db228630bdfd6d6140bb10797556893849c6d954cb8 {"fxverify":{"ciphertext":"c9a2969b01c87edef2bf5023af04194b3b7f639855a23fc5de1e96d5e4f8d644","freeze":"c06bd55efe0faaea5feb6829b2d55262e21c30528166526ac456fcb374f74c8e","receipt":"c3a14f66bc904ceb9db05538cecc0e08765976a2f6a89529de2fc83bea95b7d1"}}
~~~
