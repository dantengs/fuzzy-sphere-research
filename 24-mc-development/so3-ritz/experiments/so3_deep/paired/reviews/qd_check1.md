# Independent post-test review of qd_check1

## Independent review — qd1 / qd_check1

**Verdict: Conditional PASS.** Clear for the next preregistered stage, subject to dispatcher verification of Git provenance and archive hashes. No blocking implementation defect identified.

### Evidence

- **Provenance.** Producer commit `9db0477e47ac` and checker commit `dfeba0de176f` share all 59 frozen source pins. I independently recomputed 37 permitted source and technical-document hashes, both manifest hashes, both record hashes, all four freeze hashes, and the reconstructed checker input archive digest. All matched.
- **Numerical implementation.** The producer implements fixed integer-grid sampling, shared draws, explicit zero contributions, compensated accumulation and synchronized jackknife deletions. The checker independently reconstructs draw IDs, weighted strata, reverse contractions and explicit determinant-space comparisons. It verifies 6,322 ensembles per size, including 6,272 deletions, with independent generalized eigensolves and exact canonical replay.
- **Anti-cheating.** `paired_audit.py`, `decision.py` and `check_diagnostics.py` check coordinated replacements, covariance, eligibility decisions, rank boundaries and unsymmetrized discrepancies. The frozen synthetic fixture records 2,580 sector solves and 36 rejected perturbations. Its reconstructed payload hash matched.
- **Isolation.** All three producer manifests have empty input sets. Only `qdverify` receives authenticated producer inputs. The execution path binds manifests, freezes, task identities, ciphertext receipts and runtime records. Separate snapshots and single-use submission controls are present.
- **Chronology and resources.** Producer jobs 31197–31199 completed before checker 31205 started. All four report successful termination on `normal`, one CPU per task and two allocated CPUs. Peak recorded memory was 350,864 KiB, within the requested limits. The reverse job’s zero-second scheduler duration is consistent with its recorded subsecond CPU usage.

### Runtime confirmation

`runtime_probe.py` and `proofs/runtime_qd_check1.json` agree with the sealed proof. I reproduced the probe script and payload hashes. Reader 31213 records actual Haswell OpenBLAS libraries, single-thread operation and matching binary fingerprints across applicable jobs. Both native producers report **64-bit significands**, consistent with NumPy’s 63 explicit mantissa bits. The explicit and checker jobs have no native-width measurement.

### Qualifications

Shared native infrastructure creates residual common-mode risk. Archived aggregates cannot authenticate every unrecorded individual contraction. Same-account isolation does not establish adversarial independence.

Git and direct archive-hashing commands were unavailable. Dispatcher verification must cover committed bytes, both input archives, both sealed archives and their internal receipt bindings. The runtime proof should also be explicitly bound to the clearance record.

No simulations, decryption, scientific-data inspection or filesystem changes were performed.

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional runtime and precision evidence (`runtime_qd_check1.json`) has SHA-256 4f3c815da67dac03e081218d2cef1bcfc451497ea4db445b225009574f09f3f8.

~~~text
PASS qd1 3 1d24df0d73080b218281e1562764939c1460fe17fe3d4d9ac773f887d7fb9923 d02b58a727f83feec62bb51ddf1589bcbe6165e0a27c238d37c033921a083703 7f8852ecac450feac994af539a7ffbd1adfd8082d5768cef4788fa26172d875a {"qda5":{"ciphertext":"35139ab9727e974f3c10515f783a194d5fa66085d8a334e06835eb1efc0657bf","freeze":"4cd97f8bc5e91fb6c8b26f5bb9e98d8bca2be7602c95e41b1ca0d1554b49f7df","receipt":"2ad27dba762e5e344fb30227745f2bd87fd3aac56da002809cf1968190229efa"},"qde5":{"ciphertext":"18e2bef51ef4cbf041b91b9da659c1b6360f6df4ba7dcb17bf573df3c14dd142","freeze":"37b3e694d060913a4494b0d34ca9267f7a5eb8f042863ec02eeb0b0761cb4c23","receipt":"5f54e632e560cd1ac267a25eacacc319f42c3fdfffc721245ca17bd1c3c1d52b"},"qdr5":{"ciphertext":"4faddbb23405fa838ea57c747e64595f30047799d72ea5ff5c67a1c2f0564a51","freeze":"6f8c4efb25c1ab43d650166f7926080da7d31b27ff6b10ff6fa057eb0f124f69","receipt":"72dd69cb8d65d168104b82e5e9e5b0700abe630b1e8b60a8010c7ac6e78ec9b6"}}
ARCHIVE 7f8852ecac450feac994af539a7ffbd1adfd8082d5768cef4788fa26172d875a
PASS qd_check1 1 ed142dbafdb221eb4357023c53ce92d8fc82e40647cd78d0845c3b5f9f71e0c5 a92e50739f87cfedc428d56b1aba9358fb7b2347f24199b5ca4e8b138f7058f9 835e4bb666fd7e330d1f4f604af9ccf5057579ae416cafe343431540fe308afd {"qdverify":{"ciphertext":"bba83c2e761498246b40b69cea7a1d27349d3130dcd33401675987316cda2e91","freeze":"12ccdca6a36abf174b12d5097f8b1fe1dde0f4244f1deb2a0ebacf7c82d92d70","receipt":"7d7a40825e44579968fafc60ca8a367d59b32c745357b5d71ce7c4a41d44fa70"}}
ARCHIVE 835e4bb666fd7e330d1f4f604af9ccf5057579ae416cafe343431540fe308afd
~~~
