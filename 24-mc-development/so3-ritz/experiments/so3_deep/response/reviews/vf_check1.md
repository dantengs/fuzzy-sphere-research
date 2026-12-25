# Blinded independent review of vf_check1

**PASS — clear `vf1` and `vf_check1` for technical sign-off and progression to independent publication verification.** No blocking defect or evidence of feedback was found within the authorized scope.

### Evidence verified

| Check | Finding |
|---|---|
| Frozen sources | All 41 comparison-manifest pins matched |
| Measurement jobs | Six jobs, IDs 30527–30532, completed successfully |
| Comparison job | ID 30570, started after all measurements completed |
| Input isolation | Zero measurement inputs, exactly six measurement and eight approved anchor inputs in comparison |
| Freeze reconstruction | All seven current freezes and nine anchor-group freezes matched |
| Ciphertext receipts | All seven reconstructed receipts matched the supplied ciphertext hashes |
| Comparison source bundle | Independently reconstructed SHA-256 matched |
| Approval chain | `ve_check1` and `pf_check1` proof and approval bindings matched |

Current proof SHA-256:

`551506c23b3c659e219108975026d459188b2c2120c9c043c985138f5630ce8c`

### Scientific implementation review

The source is consistent with the frozen analytic seeds, symmetry projection, unrestricted outer insertions, signed residuals, connected response, cluster handling and transformed-spectrum checks. The comparison implements the independent density reconstruction with the correct mixed-term orientation. I found no fitted targets, reference spectra, adaptive root selection or measurement-side access to earlier matrices.

### Remaining limitations

- Both production routes share projection and fermionic geometry. A common implementation error remains possible. The independent explicit geometry applies only to the predeclared smaller sizes.
- Archive membership and ciphertext integrity rely on the dispatcher's supplied streaming verification. I independently checked their receipt bindings without opening archives.
- I did not decrypt outcomes, execute scientific code, independently inspect native binaries or verify Git ancestry. Branch verification relies on the dispatcher.

**Final publication clearance remains conditional on the separate authenticated raw-data readback passing.** No files were modified, and blindness was preserved.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 888613d. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py response vf1
PASS vf1 6 ae39087163e586ad51ac5bbd1f5fad2c1f0a3ed815350c6c76c1224e1af226e0 60565cdffec52635d3223faca2679edd05b774e8f38ca2a751ea9885de82f5ec ce9d640c28d28f5ded704bafb1648c057ee7514566b0ccd16e602b390e03a1ef {"vfa11":{"ciphertext":"13eaa5fe8e0c36f6e76f99411023103f9aa6caf1609e7e3258c8b3681e89bd9f","freeze":"b1fb21075cb240024f651910e97747d80a1b15596c3944990780e9b82a98dc99","receipt":"58a3a189db81daa5c8ab53309b659e867bdac1d5829ee2cce49c8691a8d11364"},"vfa12":{"ciphertext":"3d5d54d1e14815b9274ae6999a250ca3c3b83c95ec1bdd04a80c6a1396145c17","freeze":"21ddf2d5a787d9b1b43687d631609b5b93a48942fdd46899eff379f54896b10f","receipt":"428bad737760d350741ae31e31441108da3a8e6e7466be83b1a3fb27e1393de3"},"vfa9":{"ciphertext":"7d9d2a6a8b8c0f79623482b2f600503a3730ea7c27a34038cad0152f313b123b","freeze":"e2216ba82aedded8ad3f9943e2df088a04fb43cc85038f831b567875d5d1c775","receipt":"35d817a105c0237b005784dc37cd2cc52af3ef826305672b8d7180e9475f9264"},"vfb11":{"ciphertext":"a1990610fcde4c6934b0eceb2d655a5e8234f5c08d43cf486522c3dbce9f3e0f","freeze":"11837767658eb81dc1e225445d4027dec1dee621ba3ec8833c63bd7ae253ee04","receipt":"f048b7dbc83759d3fd06986907a15d09d26a5440c7388942e926c640b693e677"},"vfb12":{"ciphertext":"fe3519bd5bc0136fa4c4d7ec246be646d1c23e9d2d440c5fea612335b7bb9234","freeze":"fda6cc16d27e062ca3d71581c6f379eca892440ef6080eb6999e54e244c78d64","receipt":"16cf9000e8f94badd62ffdb3dbd3ca14f0b1f025c3f340dda4e5dafe058c72de"},"vfb9":{"ciphertext":"6be42df67138b0aff42b1a85aa366e233c7796cb5c1c6d28cd44cdc941b2b658","freeze":"9a8bce48280205b268c92b1b2cf39b78fad14899f4f4064712265e7d0e69a46d","receipt":"e837b554537a87a7ba43683b6a28d875731a8904a189896aa3ecf2087175e723"}}
python -I -B -S experiments/so3_deep/verify_seals.py response vf_check1
PASS vf_check1 1 c0f277ee434f5218e0f3f65c5a26447a839ea73738b4d9474ac3db6080873799 3f07c7e52252cb72f8868eb6f276f475b818ae7154a39f12eb54dc42cf2f0701 fcf131fe5dc0b910f30dfac4793c8fac34e7b35f8fdc70198bda7b212a6911a2 {"vfverify":{"ciphertext":"fe0f56adb8ff3585cfb0975eda21a66f5e9974ad0cc8c6bd75ece623290a8275","freeze":"85762b16b50127ee4f5e320069b4a938f35a0761a0dec90892bc04414f459ae5","receipt":"a632a82e2594a03e5092f053db723750f0e9a7f12d2807f3ddab9c0c7dbad10f"}}
~~~
