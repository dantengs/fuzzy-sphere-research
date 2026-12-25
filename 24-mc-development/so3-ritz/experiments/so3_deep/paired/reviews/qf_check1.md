# Independent post-test review of qf_check1

## Independent blind review — qf1 / qf_check1

**Verdict: CONDITIONAL CLEAR for the next stage**, subject to dispatcher verification of Git provenance and both input and sealed archives. No blocking defect identified in the reviewed implementation or technical evidence.

### Evidence

- **Provenance.** Producer commit `bb60b34d` and audit commit `05f0473a` have consistent manifests. All 59 fixed source and evidence digests agree across both manifests and the proof. I independently reproduced SHA-256 for 32 selected pinned files, both records, both manifests, all nine freeze and case digests, the main proof, runtime probe and reconstructed probe payload.
- **Chronology and resources.** Synthetic fixture job 31147 preceded production and recorded 2,580 sector solves and 36 rejected perturbations. Producer jobs 31283–31290 completed by 12:16:10. Independent audit 31305 ran from 12:17:55 to 12:19:20. All nine jobs completed with exit `0:0`, within registered time and memory limits. Maximum worker RSS was approximately 15.45 GiB. Slurm reported two allocated CPUs but one CPU per task.
- **Numerical verification.** The implementation independently reconstructs occupation multiplicities, integer sampling streams, finite-grid weights, complete block aggregates and reverse contractions. Each size requires 50 full ensembles, 6,272 deletions, canonical decision replay and 12,644 sector solves on each audit path. Generalized eigenproblem verification, covariance reconstruction, failure handling, uncertainty classifications and replicate eligibility are substantive checks against coordinated substitution.
- **Runtime evidence.** `runtime_probe.py` checks authenticated worker metadata, loaded-library fingerprints and native precision metadata. `proofs/runtime_qf_check1.json` records reader 31308, single-threaded Haswell OpenBLAS, matching runtime digests for all nine jobs, and 64-bit significands for all eight native producers. The audit's native mantissa field is correctly null. The probe separately requires NumPy long-double `nmant=63`. Both BLAS fingerprints are consistent across applicable jobs. The reconstructed probe payload matches `11dcf962…`.
- **Isolation and authentication.** Producer snapshots have empty input maps. Only the separate audit receives the eight authenticated producer outputs. Freeze, receipt, manifest, job, node, source and measurement bindings are enforced. All permitted sidecar metadata agreed with the records and proof.

### Qualifications

The reverse implementation shares native basis and rotation infrastructure. Common-mode defects remain possible. Runtime thread inspection is a worker-end observation. Same-account key custody provides limited protection against a malicious operator.

Sandbox and approval-service restrictions prevented independent Git and binary archive verification. I relied on the dispatcher's branch confirmation and performed in-memory technical-text hash checks. No scientific execution, decryption, physical-data inspection or filesystem changes occurred.

**Clearance remains conditional on successful dispatcher archive and Git checks. This review does not authorize unblinding.**

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional runtime and precision evidence (`runtime_qf_check1.json`) has SHA-256 ccd59fb26aecb824f022a1e1ecb04d6aa0238c3ac3b91385fed2837d1713002e.

~~~text
PASS qf1 8 95e18454066afa7099d7cd91ff54f6d31ca49739107ebc05600844718c1212e8 4f6591894235896a4cadc5ca8d3f97969bb3decfe373dddc853a5a593c983016 a831a9167a63fb3bbfeee12bd6abd8fd71d12d988ef116ff311d162c364d461c {"qfa10":{"ciphertext":"cb209cefdd5224a307e783eb10dbb777177e8b462b10b958e1046c9f3bca2742","freeze":"34ae931c4259e3b7d4a53b568296a821d70f4289444e1bfb20da18a7d67ac909","receipt":"29b5c04f5c6de98b102ad80b0a9072fa68aa8a68e9791b5bff31042e9ea35af2"},"qfa11":{"ciphertext":"77183173619e7486e7f7f503e8a3aad895c4a9f064c0ca7124798a8035d0672b","freeze":"22a56265f5581e9fed6f99eedf38cd8691f21114bc2ce797937e41eb265e3d25","receipt":"12d375e82f54ac8a797247b08160b88dc90b80b57239d90b9127c8cee553fc60"},"qfa12":{"ciphertext":"e801056404d46bc034fb11858164500b242acaaa8e6f0f5acb49769bd002e1d2","freeze":"02200ceee53a7485c78ccafad9b587be6c2664a009da7bfcf912f2f079f2f690","receipt":"6392bf75a6d5abe5087227ba41aafe6068dc8faf642bc825cb9dd0236ade5638"},"qfa9":{"ciphertext":"943567c95bd0fb0e53e660d0fcfaa3317f58705b9fb5224a31f43066fcac995f","freeze":"42404e4920bf867d2d251e502c822815b34244f10286832d15f4019b41d118ae","receipt":"34785ae92c3a8a7dd4adb5d661b5b6c56c2babfd430a447da7295ccdf9822040"},"qfr10":{"ciphertext":"d41619349845c99e3bacd70f3c5e8d699efe985bb6f736ac18aede1dc3170b32","freeze":"48a2d39575512033a014fd904be6b03828ca1ce4b6ce8d53e626eff9eaaa7c01","receipt":"316eee05a2a92cedd743ef927b0e3e4ba6babb14d029e57de9cbd8c32a86457e"},"qfr11":{"ciphertext":"aa01733587e21b3c6cbd021dcd2509b4885c750a63fa3369b0c61a3fa77842ef","freeze":"f017ea29cdd26131adb77878fe345ae9bfca9943fd38d365f715d2ea9014af7a","receipt":"4c377e4c545582570e1884c3d79e4e14ca71c6e8ddd90b470114111619ec6921"},"qfr12":{"ciphertext":"c91fe552b93f02f4a871cfab0dd0cdab6b9488f4cd521461912d3f42c795b934","freeze":"9605eaf37924b094a60086ccfe9b069827236bc1b9da85f2d370e1f62f3ccd7a","receipt":"50dc78bf41051f0e440942ee2e722e668c37425ff465fffa68f434053726ab54"},"qfr9":{"ciphertext":"8145d510099a8bc2bc28ba877d4abf7e42ccf9ffe6d3de95b72eec6963bd4d34","freeze":"9b41ab328cd5145ef49c94620fa2d191ca69a633ffb6f43d653df60a7190290d","receipt":"95a43a9ee7c936ff2040c1796926dfbfcfcb3ba762b14bb648e2e64b49072e01"}}
ARCHIVE a831a9167a63fb3bbfeee12bd6abd8fd71d12d988ef116ff311d162c364d461c
PASS qf_check1 1 15faa19b4f5adf807c04f3d9a287d9e9e3bc93b4387334cf60fcbde74a4cc640 8596bcf95e50d67c7c8cc5bce5a25258bbe07c79e6eab85ec925de39d19ed039 47a947f89f6a658ffac08eb7c89631b9bfdac2e237e44cd21f6c407331f68eaa {"qfverify":{"ciphertext":"35495844cda211ef7ed0aeca53e9ba5e7cd816b9d26369b04673edbb789b8ff0","freeze":"6cd0fd4d1117c557c9a9a11d067c98b3c83a18e62974cb52958db249d48818cf","receipt":"b5a7603d42bbae2092c35d93bfb0eda0477448ac6535ef0593f5264789d0edbc"}}
ARCHIVE 47a947f89f6a658ffac08eb7c89631b9bfdac2e237e44cd21f6c407331f68eaa
~~~
