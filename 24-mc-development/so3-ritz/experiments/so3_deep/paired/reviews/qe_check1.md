# Independent post-test review of qe_check1

## Independent blind review — qe1 / qe_check1

**Verdict: Conditional PASS.** Clear progression to `qf1` once the dispatcher independently verifies the Git bindings and both stages’ input and sealed archives. No blocking implementation defect was identified.

### Evidence

- **Provenance.** Both manifests, both stage records, 33 reviewed source and technical files, and all five reconstructed freeze digests matched their SHA-256 commitments. All 59 common source pins agree across the producer and audit manifests. The preceding gate’s metadata bindings also matched.
- **Chronology.** The synthetic fixture completed at 11:14:00, the preceding audit at 11:50:06, and producers 31247–31250 ran from 11:57:55 through 11:58:36. Independent audit 31255 started at 11:59:25 and completed at 11:59:41. All five campaign jobs recorded `COMPLETED`, exit `0:0`.
- **Numerical verification.** The implementation independently reconstructs occupation multiplicities, integer random draws, weighted strata, reverse contractions, generalized eigensolutions, covariance, uncertainty flags and replicate decisions. Per size, the proof requires 50 complete ensembles, 6,272 deletions and 12,644 sector solves in each audit direction. The synthetic fixture records 2,580 solves and 36 rejected perturbations. Its reconstructed payload hash matched.
- **Isolation and anti-cheating.** All producer input maps are empty. Only the subsequent audit receives the four authenticated producer links. Source whitelists, immutable native-library loading, single-use execution, worker access restrictions, encrypted receipts and raw-data digest checks provide substantial protection against accidental contamination and substitution. The sealed proof records `verified=true`, with matching receipt and runtime bindings.
- **Runtime and resources.** `runtime_probe.py` and `proofs/runtime_qe_check1.json` agree with the reconstructed probe payload and underlying proof hashes. Reader 31262 attests actual loaded OpenBLAS libraries using the Haswell architecture and one thread across all five jobs. Both sample jobs and the auditor share two library fingerprints. Reverse jobs share one. All four producers attest 64-bit long-double significands. The auditor’s native mantissa field is intentionally null. Peak worker RSS was 216,984 KiB, comfortably within reservations. Slurm recorded two allocated CPUs and one CPU per task.

### Qualifications

The two production directions share native basis and rotation code. Common implementation errors remain possible. Explicit independent enumeration is outside this size range. Runtime measurements are endpoint observations, and the supplemental probe is outside the automatic campaign gate.

Git access and direct archive hashing were unavailable locally. I relied on the dispatcher’s branch confirmation and independently checked readable metadata and source hashes. I performed no decryption, scientific execution or physical-data inspection. Clearance applies solely to continued blind execution.

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional runtime and precision evidence (`runtime_qe_check1.json`) has SHA-256 2045afa19631eb77b551e8adbd7d3882426eccfa8f0775736f2189a4c70dc734.

~~~text
PASS qe1 4 19c1e2bf836cbdd3f641d22e4f8634dc816f95d10782f70b12e36efe81708f79 20ebf47f28b2ffcb633715b6dcd0ab4db44570453182ebeb0502dc3c2014e5c7 1cadf04416d62f7bb167b75d5f24ac06d947a2a2223473e450f5a9bf0c855176 {"qea7":{"ciphertext":"0b198d018efbeb7dd855e47b75d5bb0f90c7ff3b5e07e0045779b196b02fdedd","freeze":"4969ea8e75055a7772336096a76a5c644dc7a19187de7135021684b429c93ecb","receipt":"88825f8982d59a4334777d7019fb5e6102f138b534bb9adc2aed50e8c555ff88"},"qea8":{"ciphertext":"cebafb566a798a7c7aa3fedfb513170c5647a5fc0132eb1746628db59975307f","freeze":"b6e6462a2d8d647f24d07131e0b716d642e3938572f6b2782ccde6a0ece9414e","receipt":"627704ca1b23346d0a4ced543bdc11aa352b3f49ccde4337e27093c6cf957978"},"qer7":{"ciphertext":"86ca7364836565ebca6d8bdb1ffd5c7fff0769bf5987a64e20967aaea0de8898","freeze":"d2719a27be463d9ff0ce6dc37acc659c996bff9b8c58b065fb5d6dd2ab9171ee","receipt":"0651b4a104740a2173d488281c4e1a763939403dba674c9cc18162b0f8cf2b45"},"qer8":{"ciphertext":"000cfb7868b4fee9b6af16edb89968072add0c8a275d2bc59aa1c4c5df739fb7","freeze":"45ce0b26028afb3034827833f6dc6747debc7c1b29ab2bd53577fb6df7c4832e","receipt":"c1efe54114a7ba1c93b27d8272d3627102b1a32c8a9a7da5a9c17d4736d36c9b"}}
ARCHIVE 1cadf04416d62f7bb167b75d5f24ac06d947a2a2223473e450f5a9bf0c855176
PASS qe_check1 1 d37717d1aa3b7443d93ba71e61f9a9722a7b95c23e2aaf6bd517600fc5232426 76e1b1ac74d13047ee4ff41f352dd82e6041418780398f53ed8ae501fbea2f54 e0021e2c2360bd5fce56fbcedd279ae20bca0fa28d0c707db3f898f8ebc0196a {"qeverify":{"ciphertext":"85c958b553d2c432b15fee2ed4bc09f2e460c5906876e3be4496e3078bad3d0d","freeze":"63f6116a6cdbaf0730592ed312336ca8bf8880838ce9a4e83182232695db3f19","receipt":"ec22a9e9acedcaa54a5e38e94e39aa5932096b3288cff79ddf1555e913fb7dfd"}}
ARCHIVE e0021e2c2360bd5fce56fbcedd279ae20bca0fa28d0c707db3f898f8ebc0196a
~~~
