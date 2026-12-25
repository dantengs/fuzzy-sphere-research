# Four-flavor SO(5) external OPE: read-only audit (2026-09-24)

Scope: existing cluster-example results only. No ED, cache deserialization, or operator contraction was rerun. The full result root is
`/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/vst_external_ope_science_20260912_9eae17e_v1`.

## Finite-N values

These are the recorded signed, phase-calibrated `finite_n_ope.csv` values, not continuum OPE estimates. N=6–9 are under `final_708e52c/n{6,7,8,9}`; N=10 is under `final_a25da0f/n10`.

| N | λSSS | λSTT (OS diagonal) | λTTT trace | λTTT isometric |
|---:|---:|---:|---:|---:|
| 6 | 11.1688827660615 | 4.5187403658711958 | 2.9980632406737744 | 3.4834347006018502 |
| 7 | 9.5453469763844794 | 3.9014495185144824 | 2.8635017284640241 | 3.3270883518531953 |
| 8 | 7.8439658490300985 | 3.1819382880052274 | 2.7679607668911608 | 3.216079785937493 |
| 9 | 6.2683182655104019 | 2.4828198483522783 | 2.6975857829915837 | 3.1343114437476896 |
| 10 | 4.950466272919158 | 1.8844512213315738 | 2.6442551884728052 | 3.0723468924233188 |

Every row's channel has `PASS` in its own `channel_checks.csv`; N=6–10 each have `SCIENTIFIC_READY=PASS` and `SHARD_READY=PASS`. Eleven entries in each size's custom CSV `SHA256SUMS` matched the actual files in a read-only replay. The result tree has no independent `VALIDATED` or `SUCCESS` marker, so these readiness and checksum checks do **not** establish independent final validation. The `STT_cross_proxy` channel is explicitly `DEFERRED_CONTINUUM_GATE` at all five sizes. The bootstrap TTT tensor convention remains unbound.

## N=10 independent repeat and normalization limitation

An independent implementation/result at `final_bd290c4_vecopt/n10` reproduces N=10 λSSS=4.9504662729191011, λSTT=1.8844512213315738, λTTT trace=2.6442551884728038, λTTT isometric=3.072346892423317. Absolute differences from `final_a25da0f/n10` are approximately 5.7×10⁻¹⁴, 0, 1.3×10⁻¹⁵, and 1.8×10⁻¹⁵, respectively.

N=10's frozen `finite_n_proxy_estimators.csv` records primary OS diagonal STT=1.8844512213256195 and OT crossed permutation=0.7776054632690617. Their absolute difference is 1.1068457580565578; the symmetric relative difference 2|a−b|/(|a|+|b|)=0.8315718928615404. This finite-size gap is substantial. The preregistered 0.15 threshold applies to their **continuum extrapolations**, so one N=10 comparison cannot alone declare that continuum gate failed. The N=10 SSS individual candidate proxies are −0.8506014983432985 (density-squared) and 5.010881175481741 (pair-squared); their continuum-spread gate is likewise outstanding.

The N=10 stress-null isolation gives β_density=1833.6660142061571 and β_pair=−712.2060113573116, normalized condition 10.748634698365509, stress residual 2.3458189749962754×10⁻¹⁸, and ⟨S|OS|0⟩=1. The N=10 state ledger binds vacuum/S/stress/T_G to zero-sector SHA `47e180b8fc086067eee19714bec5ef33f005babc36d9f1c298debdc1c6fb6770` and T_F to F-sector SHA `e23ee7cdb7aef1e51c48471c7f2a12b83e12b9b548d6334c4682760deb66b1c0`. The adapter fixes positive V vacuum overlap, VVS, and VVT amplitudes before tying F/G vacuum overlaps. The older validated φφ→S projection records a magnitude 0.19119100418625395 and separately a signed amplitude −0.04996332752972112 in its own convention; this audit does not establish a direct phase map between those two contractions.

## Exact receipt identities

| N=10 result | `SHA256SUMS` SHA-256 | `finite_n_ope.csv` SHA-256 | Readiness |
|---|---|---|---|
| `final_a25da0f/n10` | `38f934032ac8b72913e4ce1337990e21f59c9b31d9179a0771706fae2f86218d` | `7f815b20c228671d43b58be07b926e7e166e1754aa000c9e320d1ef163e6a07d` | Both PASS; 11/11 checksum entries matched |
| `final_bd290c4_vecopt/n10` | `d910bb19311f3ad1c73cc37c74c61c75b4974a5a09e8eea4a23128663dfbc05d` | `50488e52fc47954f7856064fffb34293b81460cbd2c3d011e102935056b63153` | Both PASS; 11/11 checksum entries matched |

The N=10 `cache_audit.csv` reports PASS for all seven referenced endpoint caches, including exact cache and basis hashes. The frozen `n10_charged_fg_locked_inputs.toml` contains signed complex projection roles and input SHA-256 identifiers. Existing endpoint files are present remotely; the pair01 state file is 6,335,993,459 bytes and the charged F state file is 14,547,466,206 bytes. The adapter deserializes each full cache before retaining selected states. Existing N=10 matvec performance logs show roughly 131–171 GB maximum RSS; a generic 64 GiB template would not be a justified budget for a repeat. Because the complete outputs already exist, no repeat calculation was scheduled.
