# Independent post-test review of ib_check1

## Independent blind review — `ising2 / ib_check1`

**Decision: CLEAR for controlled release checks, subject to the existing approval gates.** No blocking inconsistency was identified in the permitted evidence. Scientific acceptance remains undetermined under blinding.

### Evidence and chronology

| Evidence | Verified scope |
|---|---|
| Production `ib1` | 15 jobs, 31363–31377 |
| Production verifier | 31378 |
| Audit `ib_check1` | Job 31380 |
| Audit verifier | 31381 |
| Supplementary penalty reader | 31384 |
| Common frozen source pins | 28 |
| Distinct freezes, receipts, runtime and product digests | 16 each |

Production finished at 12:58:38, before audit commencement at 12:59:25 on December 14, 2026, Shanghai time. All 15 audit input links match their producer credentials.

Production and audit commits are `8065a06` and `c9c8c16`. Their manifest SHA-256 prefixes are `e68c97c37b5f` and `599a27e8ad28`. The supplementary evidence supplied at `5bef5f2` binds proof digest `470fc10800e5` and replay payload `8488c4af462e`.

### Scientific and procedural review

- All five mandatory sizes, two depths, nine coordinates, 225 statistical contrasts and 2,560 joint deletion records are covered by the frozen interfaces.
- Sampling, deterministic trial sums and ED occupy separate producer snapshots without cross-inputs. Sampling constructs symmetry projectors without Hamiltonian spectral selection.
- Independent replay checks operators, propagation, integer draw counts, weighted measurement blocks, generalized spectral extraction and joint jackknife statistics.
- The supplementary penalty construction provides an additional sector-selection check. It shares the underlying Hamiltonian evidence, limiting its independence.
- Acceptance code preserves simultaneous intervals, replica and depth comparisons, metric and gap requirements, strict deterministic inequalities and mandatory failure reporting. Technical verification does not establish benchmark acceptance.

### Release conditions and qualifications

Require committed approval binding both proof documents, fresh authenticated verification, and successful pending and committed readback of all 90 comparison rows. Preserve every failure flag. The separate signed-margin diagnostic must remain supplementary and cannot revise frozen decisions.

Direct Git and archive hashing were unavailable here. I relied on dispatcher verification for those checks and independently reconciled the permitted metadata. The shared runner and `spectrum.py` remained outside the source whitelist. This review cannot establish absolute absence of undisclosed access or tampering.

No scientific execution, decryption, result inspection or filesystem modification occurred. 尚未进行真实数据核验。

## Independent archive and supplementary checks

The dispatcher verified every sealed member and independently checked the complete archive hashes. No data were unsealed by the checksum tools. The additional independent penalty ED evidence (`penalty_ib_check1.json`) has SHA-256 943ebe9b53ce2b47317c24ba22072ed5789ccc09bc9f48a64188291007c97688.

~~~text
PASS ib1 15 5c3c10fba8e8bfe7e51a67ce1711e2c02915cb8ea0476f5acb88bb1f906a44d2 e68c97c37b5fc79b23efde0416b35f91c43fa41f554c8395144dbe330d0b2262 b35a8c202d1e8e06e3048152a61e2b944dc8bc6b87ed9210f011ce1751040721 {"ibr4":{"ciphertext":"bbc5f867b5e8fee77b9f7c591e570e4146a3b99347ee3f81072cce801d1569ac","freeze":"356183e676441f80d425e76f6ed6f86ad3a6f4c4e585ceaa33aee48bc5696de8","receipt":"e5293f022a4b6f070dee210d6f4995bee647ed989f979cb433c1ed6e552b0d7b"},"ibr5":{"ciphertext":"d93744acfcbb85fcf30484bffb3eeed23dca8d07ac830fa0f8648d863eb5fb4e","freeze":"b4f2a87dd8f152354697f35d3ed109f6cfa12f980e16cdbcafabc73de5abb944","receipt":"60e75161f91214c7d5ce7af8105f9bbce7b7a80e2b3eb089dc303a864fda4a1d"},"ibr6":{"ciphertext":"2215474fab1cfe1a91fd807fa600d4cc67599a333fc1c499f8cf983009ca3cc2","freeze":"25c95ff35f1136427f3cc50c87d07a739e6bec3f0150e77a06080c871e1a4ee1","receipt":"851a30ddfa7671a48e40ca96e663bcd305d1218c31d34b803449f875f70eba7e"},"ibr7":{"ciphertext":"892152f2f456743908a1c886ae2812f6c0fe70661fa0c70605caa627da9414fb","freeze":"32b0034a5aaca6cb34b89d6a7242542b49ddc72ac453c13b121795da968f483f","receipt":"e592b880f533b1c9c4e9e014048dc336446a1a957dee80261a8389264c018d8f"},"ibr8":{"ciphertext":"7166d156469ef02cd25b44bd30f8c275612de1753713f5bf0618bd0555f6d008","freeze":"489b88266b3f4cac33533d4820db5618b207f9663175a78d457477b6cace920b","receipt":"7d8a56cc48eeaf37abd8bc7017b77ba274f56b213402ffc4bb696ff3690feef0"},"ibs4":{"ciphertext":"b61ff3ab0026cc818091d0ea28f0ed3d0dbc5430201b9f496a9ec67c07f36893","freeze":"6d17d5a560f6260fe78a9fa619e6b8c2a87debcdd2d2aa41beed8ccd3128df47","receipt":"fe6aea34c266843d64fb09d12ab4c8e273977995b366f90fbca58129365a82ad"},"ibs5":{"ciphertext":"1a8b959d666fcdead73a59bdc262e0d370a93a2f7b21ebd623fc0059432cb15f","freeze":"95e1ecd57a05161c9516b256d659dd4b90273c5c2cb928db5a492ef4f04fed02","receipt":"52e91b8ca995f4f042ad2e5b767ace2661e49476729232806a6e9780c85124b1"},"ibs6":{"ciphertext":"9d1d8758188635351cca0e11d1e2d04228d340c2ae778ec8061e1762907d8983","freeze":"1af0748db0ffea3acddc8267e0f7baf4c63e2a4cf82897359d2eba16a65ae34b","receipt":"60b8ca5ce2cd5110b122b9c73f9a4ef7c2b56e07b0d08dc4c734afe288192ce3"},"ibs7":{"ciphertext":"b2f0cff6369f820c4809ab4680c13c35d954019535cd92586d51c43b9cff0611","freeze":"8da8d7e0d4c40874788caec71ec196f269c933eeb147d49365e396567d48814e","receipt":"fb4b740ec38ca14b7c96a73f464924f50e1b602f694a77302f11f90826a31abc"},"ibs8":{"ciphertext":"06284001e235245c2942c00846b8db05ab569e3b9f2c950b89d8fa79cabef458","freeze":"92edc85dad8c21ad7fac3ae7cd551f51d090b233a05a4c398ecdfe8759f205c0","receipt":"6b122ab4c75141102e9ec8543b7644f9a17126f2e4c05f4914ce7a2f6bc3f71a"},"ibt4":{"ciphertext":"d49dd029d8ff29fd985c26071a6b9508a97c072665178d79c82a5b07de5684f2","freeze":"5f2743be2d81b4c432d57dfd8b562d1c47f75641736361bee7e95b33d590f85c","receipt":"bc60cf6507da9c97b948fd0ef8c4ec7a3938a4a0193a1cc81a96eaa3d49a577d"},"ibt5":{"ciphertext":"137c4f76b2a50db93513cfd3a123598b1758424443d1d2b00a31724de9a3c36a","freeze":"76366eed5e712cbdee4eb5eb979c58fcbaa07b8ab6acff5d14a702206ea8d4b0","receipt":"4566b29373bda6dfd27df07d6702baef58eb06d201305335c414dfb2828aeb89"},"ibt6":{"ciphertext":"0c0a3398d1140af33169ae2c4428d0964dc623e7b939bb3d02652520a99cedac","freeze":"b279e2fff46c88fd2f72deaaad077240064a506fb4174473ab6ae74b01b40649","receipt":"0020a1127b9ecf4177b0c3ea87ee9f8a6ce6ad087b5016a875b002ef192ebf7d"},"ibt7":{"ciphertext":"fe162070186411a2b0296626a003f8a6b00a79377107629a24cc841f1bf79322","freeze":"07e1948d306381c262b49ad6aec235d66eed7804ed771528689178144900d43c","receipt":"493d849e22498b5684cc11d4d3fc8f2a21a8f2c25b1014b01a4027705e7b63b0"},"ibt8":{"ciphertext":"86de7523e3259326fe18709cf73a883ba2bda1a0a7077dcdc78911144b4b9537","freeze":"1db2df96a75e3ac2323e5ce914f39ff4c3af6e8dbf00307d7353bf703ed21650","receipt":"8bcf26f81f9dc94280c54b8c81256f132495c34ad8d7d5ba3c6ae71eeba263e9"}}
ARCHIVE b35a8c202d1e8e06e3048152a61e2b944dc8bc6b87ed9210f011ce1751040721
PASS ib_check1 1 ea2aa7c143c19bb80e4376f41995f11facd2b3dacc757aecb970ea806c9cf420 599a27e8ad288c06e3831bae7f4a7d2b18fba3ad1b3532d3cce097a302115346 b3099368163da1e3ef35d93726c90dac32ff1aa7dbc9d79bbf546a0c9a55225f {"ibverify":{"ciphertext":"4abfa01990cbcd359e7406bf65246bb72213677d228698811be7bbdfbbf3a6d0","freeze":"c9474824c24be2246f683aae866a4360c882fea24d436186a012ec33a327bd41","receipt":"44649a4dba97c52e29dd3b75b13ee752eb184d3b2bc9d5dfe05f1efb2f33cdfa"}}
ARCHIVE b3099368163da1e3ef35d93726c90dac32ff1aa7dbc9d79bbf546a0c9a55225f
~~~
