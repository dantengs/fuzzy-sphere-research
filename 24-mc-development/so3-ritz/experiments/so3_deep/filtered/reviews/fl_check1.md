# Blinded independent review of fl_check1

**FL validation group — HOLD pending complete archive verification.** Blindness was maintained throughout. I found no material mathematical or implementation defect in the reviewed code.

| Independent check | Status |
|---|---|
| All 22 frozen source hashes | PASS |
| Both input archives, exact membership and object hashes | PASS |
| All three reconstructed freezes and receipt links | PASS |
| Slurm jobs 30107, 30108 and 30124, sequencing and resource metadata | PASS |
| Verifier sealed archive, all seven members and ciphertext hash | PASS |
| Ordered replay receipt and checker binding | PASS |
| Producer sealed archive | **INCOMPLETE** |

The source review covered the analytic seeds, symmetry projectors, independent Hamiltonian actions, Krylov replay, discarded directions, residual checks, spectrum coverage and acceptance logic. I found no evidence of reference leakage into the trial solver.

**Remaining integrity risks**

- The verifier shares the trial seed and polynomial coefficient routines. Its independent operator construction and reverse recurrence provide additional checks, but independence is partial.
- The producer archive exceeded the read buffer. I verified its accessible headers and metadata, but could not independently recompute its complete SHA-256 or both ciphertext hashes. Sandbox provisioning failed, and the approval service returned `approval request failed` for the read-only verification commands.
- I relied on the dispatcher's branch verification and authenticated remote numerical checks. I performed no decryption or physical-data inspection.

**Verified evidence digests**

- Main proof — `fed0d952890bdf496c775ea46785d71a3ac56ef4fa6cfb1c51c9ae1dc4a0f1e3`
- Ordered proof — `9cede6c27d9b31fb370c7b187a2b54fe7162493ac064fe9b5d7ba08d20240e75`
- Verifier archive — `d8605b0e212d474506a1526b286952022b57d2c377a145cf8f28200110be518c`

The source review clears. **Final independent approval remains withheld until `fl1/sealed.tar` receives complete checksum and membership verification.** No scientific rerun is indicated by this review.

The authenticated pre-rotation spectrum replay passed. Its ordered scan, sorted and original post-rotation scans give identical counts and coverage decisions for the main and all reported optional comparisons. Supplement SHA-256 9cede6c27d9b31fb370c7b187a2b54fe7162493ac064fe9b5d7ba08d20240e75 binds the recorded checks and the source of the supplemental reader.

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 5ec4973. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py filtered fl1
PASS fl1 2 78714d3c9d03eef6fdc342ad7c0198645747f8ae4b684be9a6bf9dc47fdea26d 9df5f1da224d76941bc3df51348b0ff96e48f4281397edce589594c67f7a6086 48e5ec292169874ca1ce137e6c8cb936f1ff1982dbc6d7b9ec1a6021db5e16e5 {"flr7":{"ciphertext":"c54e3167033bc9c8a8816f361240c180a6ba98a03f2e77c6ba191b83820575f0","freeze":"8f1c6d0117cdf87e31ff2c33480b06f8bfb9229abf4548b27b078c4e5ae6ae26","receipt":"a10995356a89f9063c1adb582577aeb3d2888ed07c95f49ec9ed0a937138af04"},"flt7":{"ciphertext":"3480869c6f671acb613674e4250b47013b414abd0047c22ed28834428f1ec686","freeze":"719e37e7c4e90a2a20b6adaaf62c0867b87c0ce107d1921d417627f3d342a57e","receipt":"dc3ef754758c429e2129b9d3a953e387dbee84a76a26c286059e0346b0a36a3f"}}
python -I -B -S experiments/so3_deep/verify_seals.py filtered fl_check1
PASS fl_check1 1 9ebf6c1e73f0a482625b0666315a7281f2fcd547905b8a66a94c68974f9ce821 62463da2eccd9987ffd9fa42926e84d1daab01c134817f4a24a767c88cfd8171 d8605b0e212d474506a1526b286952022b57d2c377a145cf8f28200110be518c {"flverify":{"ciphertext":"1c53e79785b900891ea711b6ff9f505a703117ab8bd012ca4287dc40e3925c1b","freeze":"b13a433fe6d8dbfeeacb585e3494b77058a5999c2e7a9eed008adb8d15300770","receipt":"9fcd7db8dc2a3336f3b9b58db48ae6fc66d1f11d0852745e92562671ee74bfb0"}}
~~~

An independent second reviewer expressly conditioned technical clearance on the two commands above. Both invocations returning `PASS` clear the outstanding filtered ciphertext checksum and membership requirement. This excludes any claim about physical correctness or decrypted contents. The full independent checks both passed. This resolves the preceding hold without changing or rerunning either producer.
