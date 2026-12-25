# Blinded independent review of pe_check1

**PASS — `pe1` and `pe_check1` cleared for the next preregistered submission, `pf1`.** No blocking implementation or provenance defect found. Publication remains gated.

### Independent verification

| Check | Status |
|---|---|
| All 26 frozen source and configuration hashes | PASS |
| Native library SHA-256 and build bindings | PASS |
| Both reconstructed input archive digests | PASS |
| All 16 authorized technical metadata files | PASS |
| Three independently reconstructed freezes and receipts | PASS |
| Production-to-verifier input bindings and chronology | PASS |

Production jobs `30355`, `30356` and comparison job `30365` have consistent completion records. Archive verification jobs were `30359` and `30367`.

**Reviewed proof SHA-256**

`fac0a79760e3309e306b44cf927dbb2b94f74d13ebc476c49c8f1e1e718d3fcf`

### Scientific implementation review

The analytic seeds, symmetry-preserving cap, projection kernels, unrestricted outer Hamiltonian insertions, signed residual calculation, fixed metric cuts and reconstruction agree with the frozen design. I found no reference-data injection, fitted targets, adaptive selection or feedback into production.

Two limitations merit recording.

- The quadrature legs share transition and projection code. Their agreement cannot exclude common implementation errors.
- `cap_audit.py` includes `explicit` in its general checklist, although this group correctly skips the small-system explicit validator. That label should not be interpreted as independent explicit validation at these sizes.

### Verification boundary

I independently reconstructed the receipts using the supplied ciphertext hashes. Archive membership and ciphertext inspection rely on the dispatcher's supplied checks. I did not decrypt outputs or independently inspect physical values. The authenticated numerical reconstruction is supported by the reviewed code and proof record.

Git access was restricted, so I relied on the dispatcher's branch verification. No scientific code ran, and no files were modified. Blindness was preserved.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 888613d. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py capped pe1
PASS pe1 2 60d2da9f8b3773fd3e4a56179e8be7a3dc392540e52de357c903a94fee5af241 7417cafad4cd456a425ca24b04f6d5d86c68d799eb02f87a4a7b5eb797e400cb a21383362043b2507ec90f4f60169b71097b478ef95407e3725a8e9be0c7d4d8 {"pea7sjt":{"ciphertext":"d65f01e63582598b837b81d1647f32261d7e63bf2b6b6fe8ffad06dcb75ab987","freeze":"bf0021eff20bd416fb23def67a928abaf9db482057f6b5ccb639c7213350a05b","receipt":"ee2ecf1af0725ffb89acfc41383d48abf7f85550b921172ccdb45da0023c3eb1"},"peb7sjt":{"ciphertext":"25bceb0656ba6003e16f75d12d745565d88ad4225f007ba46d2a85b65f41d4c4","freeze":"c64b25570d68d91b5642a0414577c11548848ab8f823bd1cd665d6a797208e1b","receipt":"4da219d132df73d23bcc1af68ae9188f4dc119c3508dab2a5639e6370d305da1"}}
python -I -B -S experiments/so3_deep/verify_seals.py capped pe_check1
PASS pe_check1 1 f2129690a486ac2cf444263802734970fcd8cd84bc2158af0c835c81bab874a4 bab0b703cc74b8b7454b7bf11a89e496171d7f747ad7128fecff0e32f5264890 37b70a07a41d67d7ad22471ba9f5500d1764fd7361f144df0f00fe7e05f4faf0 {"peverify":{"ciphertext":"bc64f0f32623c663f5e5d19c447d1c390dae77d8ffffd6a8b92a95699bfb13ba","freeze":"ccf8cee5e8e92c75e48a5c1943a9fc8ef0b514837baaef4575732379f3fad5c7","receipt":"9cf87c9c7571fc39f4be138846250749cfe415973fcc8013b0bf67542716d1c2"}}
~~~
