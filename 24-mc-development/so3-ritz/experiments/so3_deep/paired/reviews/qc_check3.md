# Independent post-test review of qc_check3

**Verdict — Conditional PASS for advancement to `qd1`, subject to dispatcher hash verification and formal review approval.** No blocking implementation defect identified.

### Numerical verification

- Production implements the frozen sampling law, integer-grid probabilities, independent random streams, paired block deletions and covariance propagation.
- `paired_audit.py` independently reconstructs occupation inventories, random selections, weighted matrices, generalized eigenproblems, statistical diagnostics and acceptance decisions.
- The sealed proof requires 50 complete ensembles, 6,272 deletions and 12,644 sector solves per size for each reconstruction route.
- Synthetic fixture `matrix4` completed on Slurm job `31147` before production, recording 2,580 sector solves and 36 rejected perturbations.

### Authentication and isolation

All 59 frozen source digests agree between both manifests and the committed proof. The audit manifest additionally binds the producer record. All four job IDs, freeze pins, tested pins, receipts, archive metadata and runtime digests are mutually consistent.

Producer snapshots have empty input maps. Only the subsequent audit receives authenticated producer artifacts. Native code uses reproducible double compilation, disabled fast-math and contraction, digest verification and sealed-memory loading. I found no evidence of reference-result injection or outcome-dependent selection.

### Chronology and resources

| Stage | Slurm jobs | Completion |
|---|---|---|
| `qc3` | 31155–31157 | 11:27:41 |
| `qc_check3` | 31162 | 11:28:41 |

The audit started 44 seconds after the last producer finished. All jobs completed with exit status `0:0`. Peak recorded worker memory was 98,800 KiB, within requested limits. Slurm allocated two CPUs per job with one CPU per task.

### Runtime confirmation

`runtime_probe.py` and `proofs/runtime_qc_check3.json` record reader job `31167`. The probe checks authenticated runtime metadata against actual BLAS library file hashes. All four jobs report single-threaded Haswell OpenBLAS. Sample and reverse native metadata confirm **64-bit significands**, consistent with NumPy long-double precision. Eigensolver operations retain their declared binary64 precision.

### Qualifications

Reverse and sample implementations share native infrastructure. The explicit independent route mitigates this common-mode risk. Python audit hooks and same-account encryption provide limited adversarial isolation. The runtime proof is supplementary and is not explicitly enforced by the advancement gate.

Git and independent archive hashing were unavailable locally. I relied on dispatcher branch confirmation and cross-checked permitted metadata. Clearance requires dispatcher verification of source, archive, receipt, proof and runtime-probe hashes. No scientific data were inspected, decrypted or rerun.

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional runtime and precision evidence (`runtime_qc_check3.json`) has SHA-256 094867d283de1be396c9c5c074690da8d92a64d5bfbb737e1326742e30ed7ca7.

~~~text
PASS qc3 3 7f87af1bbdb66c82520badfe39d773755a7e09c292648c7e6cb0bdbc4e35175a 0fe712beca3fa8c8e4ec2a7690b0bb9f0f604220d5b06cb9d88049ce123847d2 37ec07ef01517703c4e073c59f1b658ff3a2bda640f7f74ab06ebbc5372d197f {"qca3":{"ciphertext":"d7ccd87abdcc6e3b979b41dbc2502bb36594f108de12862603700ee4f0cfe849","freeze":"c65e1df5c84646712e4bc0367d9261f7f7ef9c6e69e2b7900f48b525e839390f","receipt":"a17dca3d415c39cf0bd3d59edc4537572cd4d3a81867903d9867ad8415d95ca8"},"qce3":{"ciphertext":"72bec092497ac06946b7873fdfdfc3be33655a707d92cbcc76613f04ce65049c","freeze":"a600d50f671d990a6d0f08e3341214d945081185c1af570b92ed8d2abdb4e7ea","receipt":"ad5ca140c2b6faea105a2a4b7db10522e2a1b34f6405da54bb87ccc7a3202055"},"qcr3":{"ciphertext":"f295d2122927cd9122f3d34295a9101a0d9f42e68a25a666c5e7fa9e098b2215","freeze":"63b9d8748c26ba1a025d483f5e25887b90e5369a49171b5e2817486267d38b92","receipt":"a87be350b9cfcbf94894cc07466b66111685b2aa407a8e18fd7d3e145dc1d50d"}}
ARCHIVE 37ec07ef01517703c4e073c59f1b658ff3a2bda640f7f74ab06ebbc5372d197f
PASS qc_check3 1 210fd3be5463fe54d96305099357cbd61cad04f3ac04c5c1914bda5d713ded1f a6db1e8f5d6b78b624fcab2fb49dd5dc3eefce3923eee6814f17ab75b74da6d1 627f38aa3032eb631b03035d32a39a331e15d632b192ee1125ffc738f3bdb11f {"qcverify":{"ciphertext":"1ebbeb7e6f98723102c4250d180373b1ef659a02ef62c3e96fd5992521574027","freeze":"d6ffb50a2cf022ed66e51f5e670553dc84ed1c79b29a608ac2e13eac7b7a958a","receipt":"28a3ad357e63fdc3a662ceb92caa4365df1a5320814d839759eac0dce5c00ded"}}
ARCHIVE 627f38aa3032eb631b03035d32a39a331e15d632b192ee1125ffc738f3bdb11f
~~~
