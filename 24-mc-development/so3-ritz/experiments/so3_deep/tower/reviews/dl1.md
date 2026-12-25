# Blinded independent review of dl1

**DL1 — PASS. Cleared to proceed to the next technical gate.**

| Independent check | Status |
|---|---|
| 29 manifest pins, including 20 frozen sources | PASS |
| 22 upstream source hashes and approval chain | PASS |
| Both input archives, exact membership and object hashes | PASS |
| All three reconstructed worker freezes | PASS |
| DL1 sealed archive, seven members and ciphertext receipt | PASS |
| Slurm job 30244, completion and resource metadata | PASS |

The two operator constructions, connected amplitude, moment identities, commutator bound, sensitivity flags and publication conditions agree with the protocol. Only the authenticated `flt7` trial input was linked. No material defect or evidence of reference leakage was found.

**Residual risks.** Both implementations share diagnostic orchestration. The independent moment verifier checks algebraic consistency but cannot independently reconstruct unstored vectors. The diagnostic’s `reference=True` setting also disables the generic reference-import guard, although the inspected sources and snapshot show no reference eigensystem use.

**Verified SHA-256**
- Proof `65de24e0e8b2d5b1026f816ddad014def291ddc2d0693549e1304ac05e8b0931`
- Sealed archive `1b59dbf07ad8e9ed03f8ea09f88a6815ef4408d1b32c5c6d39212e1c01b3c7b8`
- Ciphertext `75551db561f87eb20383ada4e35586cb233008489f53eacbd05e2f7593547da3`

I relied on dispatcher branch verification, the documented complete upstream archive check and separately performed authenticated remote moment checks. No decryption, scientific execution, physical-data inspection or writes occurred. This clearance covers technical integrity only.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 5ec4973. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py tower dl1
PASS dl1 1 52e11e55e101f9afa3adc82b0580833c739423c95214774ea6cc391d66cd5031 8a8e5df56777d1f97ca8930868ff17417d6c3e7a2eae3192831af63d6781f7b3 1b59dbf07ad8e9ed03f8ea09f88a6815ef4408d1b32c5c6d39212e1c01b3c7b8 {"dl1probe":{"ciphertext":"75551db561f87eb20383ada4e35586cb233008489f53eacbd05e2f7593547da3","freeze":"ca0226abd3b773d6c55042acbdc677bd6b4c5ddff5f60b8e3368c07ac88906e3","receipt":"c02feff7f13fe0e1c09fffd179470a42c8ddf995fb9b890eb7a9703977cddaa8"}}
~~~
