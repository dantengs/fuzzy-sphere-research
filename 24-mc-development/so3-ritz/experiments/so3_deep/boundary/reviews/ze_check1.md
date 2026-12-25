# Independent post-test review of ze_check1

**Verdict — conditional clearance for `zf1`, subject to dispatcher hash verification.** I found no blocking implementation or data-isolation defect in the permitted technical evidence.

### Evidence

- **Provenance.** Producer `ze1` at `8079a71d` and audit `ze_check1` at `ffb9ac61` share all 38 source pins recorded in the proof. Both bind the preceding `zd_check1` clearance. All 208 metadata consistency checks passed, covering job definitions, identities, freeze pins, preflight pins, receipts, archive declarations and audit input links.
- **Chronology.** The preceding audit completed at 10:33:57. Producer jobs 31111–31116 started at 10:42:55 and finished by 11:39:43. Audit job 31185 ran from 11:44:25 to 11:44:27. All seven recorded successful completion. Archive verifiers were 31172 and 31186.
- **Numerical safeguards.** The implementation independently constructs explicit and streamed representations, checks both summation orders, validates uncompressed and compressed matrices, and independently reconstructs retained subspaces, generalized eigenproblems, coefficient membership and signed variances. The contact checker includes four negative controls.
- **Isolation.** All producer manifests declare empty upstream inputs. The audit receives exactly six authenticated producer links. Source whitelisting, sealed native-library loading, single-use execution, private output capture and authenticated encryption provide substantial protection against accidental contamination.
- **Resources.** Recorded peak memory was approximately 30 GiB, within the relevant reservation. Aggregate worker CPU consumption was approximately 1.75 hours. All elapsed times were within their limits. Slurm records two allocated CPUs and one CPU per task.

### Qualifications

`check_nested.py` independently checks direct-parent and intermediate nesting bounds, flag consistency, sensitivity and derived quantities. `proofs/nested_ze_check1.json` records successful replay and binds the checker and primary proof. **The campaign gate does not explicitly require this supplementary receipt.** The dispatcher should verify both recorded source hashes and retain the receipt as a clearance condition.

The two streamed legs share implementation code. The independent explicit path materially strengthens this campaign, but its coverage ends here. Same-account key custody and Python audit hooks also limit protection against deliberate privileged interference.

Git and direct SHA-256 commands were unavailable, and escalation requests failed. I relied on the dispatcher’s branch confirmation and static metadata comparisons. Independent verification of Git blobs, archive bytes, ciphertext hashes and nested-proof bindings remains outstanding. No numerical execution, decryption, network access or filesystem changes occurred.

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional nested comparison evidence (`nested_ze_check1.json`) has SHA-256 5811ec16c6af3b25e8a65a6f4c8b291495c945dd3eed62cc239090907d938970.

~~~text
PASS ze1 6 3ebbe4a6913043d7e2907543bc1a18ce181c78ef369a1869c60581511cf8f0bf 22a40298a823c5a75fa1f67aeb501c5a588792dec498e80b9bcf323bcfe722ed a296f1a7407310fb0ecfa37c7cccc08ad816ebbd658e853caedc838a54ad61b1 {"zea7sjt":{"ciphertext":"cabe534a3fc8d59820ba5d1f60237c7e32e860bf5aa8f2f151ee25c162827306","freeze":"aabdc3ab7b2a527a8d466c8d9f13afad12a016e6a54b15f5dd55d212f94eefc7","receipt":"24a32fd841ef8399450f060cea538a9ef35ccd695b8dc423f5f5fe3f0207f752"},"zeb7sjt":{"ciphertext":"905e1d267a1345a9447407f8252d902f5c81425e47d863eb3464589ab0016681","freeze":"f35f9fcf58405f0578e65180657550598afcdbf54713edf013d35cbb531869c9","receipt":"116e777d9613b67121427d95fbeeb3815409c3e9acbfefcde1c4ed1542711b0c"},"zee7sjt":{"ciphertext":"59f59d53cbffe9c3c01af1a1cdbe6cef9c234fbe2b8a9cf86b060d1ba4bf7b0b","freeze":"d520dc0dcfc3490ebf17ea88eb5ec58670a9d30e79224d827165a9382bb18bc2","receipt":"8c2f380075620874452191342bbfb9a4c3c744cb6f969e86755ced5de0e11e37"},"zee8j":{"ciphertext":"eef786ed3afa04bb6dc1ada27dac0ae29e76d569c328d383c7c6bed3b3512d3a","freeze":"4c0f0e48676dfb5a0b167b35fd04bce3e7acafe219886d358f2576f7b7a14785","receipt":"4acb73ff3e8c112cb86b9f99af11e010cbd8979d1f3de945f52cfc4b743a27fb"},"zee8s":{"ciphertext":"c37c856e1e634185b05419c410ad5292ed610984171c60d0a4e91607617b4270","freeze":"5fbfcddcad2cd2a5a2c1b85fa1907bd5df02c9c973a4f3c017d34ef82acf1192","receipt":"e1cb348d4448901c0d7dba00288939f1aeecd813f94a5f0d7f1dee40c8956063"},"zee8t":{"ciphertext":"5f1437a9a1e93e61e0168f80349ab3b657b4a39ab9518b9ca613e818e63bd539","freeze":"52d99e1f7b1d8b4b3e5bd30bd66155b342da6ccdf3669c0bd78569a3dbecfc76","receipt":"3f2e1942ee70163901eb662f22b42164db0c323d4274d038ebdd3c81ab2a5113"}}
ARCHIVE a296f1a7407310fb0ecfa37c7cccc08ad816ebbd658e853caedc838a54ad61b1
PASS ze_check1 1 c002e42fbf618fed913ef96ba94d230eb7c0bf343de7b479dea123264267a21a ef96ac1cc0d90ffb72da36c18eaa9c09cdccc8f0fd9079c0e1efce953e95c8f9 2918c530961169e04d292c631042df0213e5315ece0851d461706ace0095b180 {"zeverify":{"ciphertext":"1b5bacf626a7d289edd6933e3bc643f94d85d76e3b8bc776c5794633c66bcc9b","freeze":"26b47789cd4b93f9bf97a7a662fd563327b6393bb9ad5d11174379381f1a6a2a","receipt":"90a26ba230182010d76f6e7d57041b4792f2586532090abf4b0c5bf8e69752c0"}}
ARCHIVE 2918c530961169e04d292c631042df0213e5315ece0851d461706ace0095b180
~~~
