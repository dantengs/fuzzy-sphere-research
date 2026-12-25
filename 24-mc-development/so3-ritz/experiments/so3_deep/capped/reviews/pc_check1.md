# Blinded independent review of pc_check1

**Verdict: CLEAR `pc1` / `pc_check1` for advancement to `pd1`.** No blocking mathematical, implementation, or provenance defect found. Publication clearance remains pending.

### Independent evidence checks

| Check | Status |
|---|---|
| All 26 pinned source hashes | PASS |
| Native `orbit.so` SHA-256 and build bindings | PASS |
| Both independently reconstructed source-archive digests | PASS |
| Both manifests and stage records | PASS |
| All four reconstructed freeze and receipt hashes | PASS |
| Scheduler metadata and comparison input bindings | PASS |
| Submitted ciphertext hashes against receipts | PASS |

The three production jobs were `30284–30286`. The separate comparison job was `30289`. Both archive verification identifiers agree with the records.

**Reviewed proof SHA-256**

`1c74c0b48d3c11c0b60de8e197a051befa550cb7053b8f32e8e4d99bc3d614a6`

### Scientific implementation review

- Analytic seeds, fermionic signs, capped recurrence and deflation agree with the design.
- Both outer Hamiltonian insertions retain contributions beyond the cap. Signed full-space residuals are preserved.
- The explicit validator independently constructs charged and neutral geometries, Casimir projections, Hamiltonian actions and symmetry checks.
- The reconstruction checks retained-space generalized eigenproblems, normalization, residuals and calibration.
- No reference-spectrum injection, outcome-dependent selection, fitting or feedback path was found.

### Nonblocking findings

1. `cap_audit.py:122–130` and `reconstruct.py:266–270` omit direct sensitivity comparisons of the stored `s`, `j`, `t` gaps. Include these in the publication checker using the frozen tolerance.
2. Both streamed legs share the rotation kernel. The explicit validator supplies the independent geometry check. This wave does not exercise the additional scalar seed branches introduced at larger sizes.
3. Reconstruction shares the metric eigenvector calculation with production, although it independently checks the metric spectrum and solves the retained generalized pencil.

### Verification boundary

I relied on the dispatcher’s branch verification because local Git access was restricted. I independently reproduced the technical hashes, including the native binary digest, and reviewed the supplied archive-check evidence. I did not reopen sealed archives, decrypt data, execute scientific code, or directly verify plaintext numerical outcomes.

Blindness was maintained. No files were changed.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 6db52b7. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py capped pc1
PASS pc1 3 7d0652319000419069f28166db496df6d6a1f678b4d7156ce3dc38678c6853dd 2de37e3eaa58f709e403abcad91e730c63c31c3f4bd921cf9d40e289c4ce39c0 c8697de71b9381be90e9554e86028dd97b9ace3668a5eec1a1699b20f823564c {"pca3sjt":{"ciphertext":"a1897e7b022549636cc6e1f02c708ffce2a8017c063d612ebda3eaa8571d7cf5","freeze":"4e28347c17203d1443ec5bf47fab7ec2abf137a4050159f4f206f60fb02fd611","receipt":"5124def46a45fa1314b62c3a4a99577abcec0ebcf271f63912f92466410c14f6"},"pcb3sjt":{"ciphertext":"b42de05b6cb14180155c3b9e26333694e031ebd3f4b253cc779ecf2e4d745c9a","freeze":"c63a148c084af16aaba68f81b2292b9999a90eae75ecbefd61849002597458fb","receipt":"8db2503c734eb4e65b7007a1426023d539b1bd10ff7fc1cb6061f57908d7b429"},"pce":{"ciphertext":"b6b3fde22f6fd7b94def05e163528d88c1faebfebf482b8fcc4656535dc24a97","freeze":"02e8eafea09345cd4da60d94ff68c8c9e091b7a2c2bb404c72cb8443d9df832f","receipt":"a4cfd1ad079159bfcaea8a2e441189efdb7c9b21ffcd475c537a150b63c04d7e"}}
python -I -B -S experiments/so3_deep/verify_seals.py capped pc_check1
PASS pc_check1 1 e732b75f860461167907e4b3c0c673ca07fe8f2de0d476981565c5eec4804516 0ba371dda93bf5b9b3993c67ef21bdcdc0b594f395bc053eafb581eb61e2134c 85701a430e86340cfaa742afa6205745618082f869e3c790901b330fa58a1ac8 {"pcverify":{"ciphertext":"f6cfeec216ea8c2324fee54ea5d62317566734ffa82e38a986ecc51f30976014","freeze":"b49feb8e54a6d22b3d0880d1cf5d749d53b0b0475b5b55b555c0d4eb75ef5312","receipt":"6bd48bf4f178bfd2f5bb9453368da0ea7c354211d708bdba58cf57f9a631beeb"}}
~~~
