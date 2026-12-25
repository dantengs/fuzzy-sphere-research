# N=11 Zhou singlet insertion, integer core stage

## Scope and provenance

This stage reused the completed 18-block N=11 Zhou DQCP eigensystems at
`g*=0.9753477137817606`; it did **not** construct H or solve any eigenstate.
The frozen source is `Zhou_v0.0.3-freeze` commit
`541543104f00677adcaebbd1adfd61806df92130`. The immutable N=11 input
root is
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40`.
Only `(sA,sB)=(0,0),L=0/2` source vectors were loaded. The independent
output is `/nfs/work/researcher/ZhouSingletOPE_N11_20260924/results/n11_core`.

The local insertion candidates are `Bρ=ρ†ρ` and `BΔ=Δ†Δ` at ranks 0 and 2,
using the same pinned `ZhouGenerator.jl` (SHA-256
`e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a`)
that passed N=4/6 four-flavor Terms and actual-state tests for N=10.
An additional **odd-N** N=5 test independently compared all rank-0/2 m
components with four-flavor Terms and twelve deterministic occupation-state
actions each: 12/12 groups passed, maximum relative Terms error `4.94e-16`,
action error `1.76e-15`. The small-gate CSV SHA-256 is
`8171daf4362520885cd618701196ce0a712c16c712f9badbc18d348ebcc5f9c2`.

## Saved states and raw operator responses

States were selected by `(E,L,C₂)`, checked against their payload/index SHA,
H/C₂ residual and norm, then checked under segment exchange:

| State | `(L,index,E,C₂,P)` |
| --- | --- |
| vacuum | `(0,1,13.907015245143073,0,+1)` |
| φ₀₀ | `(0,2,14.843172891728013,2,−1)` |
| S candidate | `(0,5,18.404368219571314,0,+1)` |
| spacetime stress | `(2,2,18.688167513632916,0,+1)` |

The maximum target H and C₂ residuals are `1.10e-13` and `1.30e-13`.
`Γ²=n_A−n_B` at `R²=N=11` fixes
`<φ|Γ²|0>=+0.25350438455428614` and
`<φ|Γ²|S_raw>=+0.04975970398865101`;
the signed ratio is `+0.19628735051718732`. The independently computed
integer φφ route agrees on this normalization and ratio.

| Candidate | raw `<stress|B₂|0>` | raw `<S_raw|B₀|0>` | `<0|B₀|0>` | `<S|B₀|S>` |
| --- | ---: | ---: | ---: | ---: |
| Bρ | +0.0002925738400314116 | −0.0008433106551211531 | 0.0909201408820266 | 0.09155496332138947 |
| BΔ | −0.0013088424589064757 | −0.0008646256542205671 | 0.03194467409230901 | 0.027666489757804537 |

The raw data were atomically written before calibration. The stress response
row has positive first component. The S response row has negative first
component and is multiplied by `−1` **only for the real 2×2 calibration**.
Solving `R_aligned β=(0,1)` gives
`βρ=964.7053844694598`, `βΔ=215.64670133716785`, normalized condition
`4.819177447768201`, stress-null relative residual `2.60e-17`, rescaling
replay error `1.15e-16`. Thus `Z_S_raw=<S_raw|O_S|0>=−1`, whereas
`Z_S_aligned=+1` for `S′=−S_raw`.

The vacuum expectation of `O_S` is `94.59991305891025`. The centered S
diagonal is `−0.3101597140128405`. In the saved Γ²-anchored S convention,
the signed finite-N SSS diagnostic is `+0.3101597140128405`; with
response-aligned `S′` it is `−0.3101597140128405` and signed φφS also flips.
These are **finite-size operator proxies**, not certified CFT OPE coefficients:
N=11 K-primary identification and a continuum extrapolation have not been
completed. T_F/T_G STT is a separate dependent stage awaiting a verified
half-integer `L=0` checkpoint.

## Resource and immutable receipts

Job `2979` ran on example-node-384-2 with 32 physical cores and a 192 GiB
limit. Elapsed wall time was **817.64 s** (13 min 38 s). GNU time recorded
peak RSS `16,664,256 KiB`; Slurm's live sampled maximum reached about
`22,753 MiB`. Both are stated because the sampling methods differ.

| Artifact | SHA-256 |
| --- | --- |
| Frozen integer L0 eig payload | `137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1` |
| Frozen integer L2 eig payload | `f8f9506b7a5cb7ba5311e3de2412ea68b8254b8e5db328f87c78efd6f3f98294` |
| Frozen N11 segment payload | `1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5` |
| `core_raw_candidate_responses.csv` | `3af7e6e01782dae718a25ec57ef8cfb76a0d291fad5d856ed4b7f268417c0c20` |
| `core_singlet_calibration.csv` | `ff66a88fdbb4c345ae7eeb0e7b8b9c452d5cbc93b04e215ae900c630a90ccda4` |

The output directory includes `STATUS` and an atomic `SHA256SUMS` manifest.
Local copies in
`X:/research/fuzzy sphere计算优化/ope_n11_singlet_route/results/n11_core`
passed the same hashes. The Julia core runner SHA is
`6b598248f16a0224bd22f5fd5e6c2eaf17973eafc0c2a6564767995636811ae7`.

An independent Python script re-read the two raw candidate rows and the core
manifest, recomputed the normalized 2×2 condition number, β, stress null,
both S overlaps, vacuum subtraction and both signed SSS phase conventions.
Its maximum replay difference was `8.88e-16`; the create-only remote receipt
is `/nfs/work/researcher/ZhouSingletOPE_N11_20260924/results/n11_core_independent/n11_singlet_core_independent_audit.json`,
with local copy in `ope_n11_singlet_route/results/n11_core_audit_final` and
SHA-256 `bcb722b04f07e5071ff6f59c4cb72f0b3f0e1c9001d22ad72f7c30dbbc212732`.
The verifier source SHA is
`1ad2978a04fac640d37626366bab08c6a53f724189d83845e3487533ee8bd875`.
