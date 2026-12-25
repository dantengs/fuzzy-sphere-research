# N=10 half-integer SO(5) φφJ completion

## Purpose and preserved inputs

The frozen 18-block result `Zhou_v0.0.3-freeze` (Git commit
`541543104f00677adcaebbd1adfd61806df92130`) contains integer segment
spins `sA≤sB=0,1,2` only. It cannot contain the weight-(1,1) φ and current
states used by the September four-flavor φφJ contraction. The existing 84-edge
density atlas and its 95,654 rows were not modified.

This extension uses the pinned frozen `FuzzifiED`/SO3lver Hamiltonian and
even-N Casimir phase, constructs only `(sA,sB)=(1/2,1/2)` at `L=0,1`, and
applies the same local `Γ²` vector-density insertion. The two segment
highest weights are `2Sz_A=2Sz_B=1`, total `Ne=2N`, `2Lz=0`, and composite
sector `(2N,0,2)`. The old four-flavor flavor order `(1,2,3,4)` maps to the
frozen two segments `(1,3)/(2,4)`, so `Γ²=I⊗τz` becomes `n_A−n_B`.

## Exact dimensions and small-N gates

The dimensions were first computed independently from fermion occupation
weight characters: for each segment particle number, finite differences in
orbital and flavor weights isolate the `s=1/2` multiplet multiplicities;
SO(3) triangle coupling then counts the composite `L`. Frozen
`BuildSegSpaces`/`BuildCompSpace` confirmed them directly.

| N | L=0 dimension | L=1 dimension | L=2 dimension, unused |
| ---: | ---: | ---: | ---: |
| 4 | 10 | 22 | 28 |
| 6 | 180 | 508 | 778 |
| 10 | 394,570 | 1,172,134 | 1,915,904 |

The low-N probe rebuilt the exact frozen H and corrected C₂ in these blocks,
selected states by sorted energy and C₂, and used `GetDensityObs` at `R²=1`
with the previously validated vacuum-to-φ denominator. This reproduced the
same-g independent September four-flavor calculation:

| N | φφJ new / old | φφT from weight-(1,1), new / old | max H residual | max C₂ residual |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.734332872699897 / 0.7343328726999043 | 1.101456463881862 / 1.1014564638818614 | 2.38e-14 | 1.42e-13 |
| 6 | 0.7504299632109214 / 0.7504299632109654 | 1.151548928698044 / 1.1515489286980547 | 1.24e-12 | 2.92e-12 |

## N=10 checkpoints and identity gates

The isolated cluster root is
`/nfs/work/researcher/ZhouOPE_v003_20260924/checkpoints/n10_half_weight11`.
The frozen N=10 checkpoint root was read only. Job 2926 built one segment
space and atomically saved it; Job 2927 reused it, built H/C₂ segment
operators once, then solved and atomically saved each necessary L block.

| Item | Saved content | SHA-256 payload | Gate |
| --- | ---: | --- | --- |
| `segment.ckpt` | 97,385,616 bytes | `caf52bbd0c4b9de58977a5a8b3d3c7e2705687ddf67b96402709b308554e9c47` | L0/L1 dimensions exact |
| `blocks/L0/eig.ckpt` | 17 states, 53,663,491 bytes | `1f861c590b26cb9ec8251bef546fde5a372375f284c29e3f5ea6d7fd43f88c65` | boundary gap 0.06973, max H 8.54e-10, max C₂ 1.84e-9 |
| `blocks/L1/eig.ckpt` | 16 states, 150,035,065 bytes | `e7cb352d87cb98b9aa3d0fcdb486af5a064c927f1f5f329f2e0e391383f7` | boundary gap 0.23334, max H 2.06e-10, max C₂ 1.91e-10 |

Both eigen checkpoints include a separately hashed index with the exact
model/source metadata, dimension, ordered energies and vector shape. The
saved vectors and segment basis were copied to the local workspace and every
payload/index hash rechecked after transfer.

The target states also reproduce the old N=10 four-flavor quantum numbers
and exchange parity:

| State | New `(L,index,E,C₂,P)` | Old `(E,L,C₂,P)` | parity residual |
| --- | --- | --- | ---: |
| φ11 | `(0,1,14.267767806626601,2,-1)` | `(14.267767806626569,0,2,-)` | 5.43e-15 |
| J11 | `(1,2,16.565310379798525,3,+1)` | `(16.565310379798575,1,3,+)` | 2.42e-14 |
| SO(5) 14 tensor T11 | `(0,2,15.68456612890957,5,+1)` | `(15.684566128909573,0,5,+)` | 5.17e-15 |

## N=10 finite-size OPE result

Job 2931 applied the `Γ²` local density in the half-integer blocks at the
September radius convention `R²=N=10`. The common vacuum-to-φ density
normalization was `|M₀φ|=0.26132676975245217` from the immutable 18-block
atlas. Thus

`fφφJ = √3 |⟨J11||n₁||φ11⟩| / |M₀φ|`

with signed forward reduced amplitude `0.11430223970160332`, yields
**0.7575851749502432**. The old September K-projected value is
`0.7575851749503043`, an absolute difference of **6.1e-14**. The reverse
reduced contraction, converted to the same `m=0` convention, agrees in
magnitude within `1.39e-17`.

The redundant internal SO(5) tensor contraction gives
`fφφT=√2 |⟨φ11||n₀||T11⟩|/|M₀φ| = 1.1861770872268755`, matching both the
old weight-(1,1) value `1.1861770872269009` and the independent
18-block T55 result to about `3e-14`. Here **T11 is an internal SO(5)
representation**, distinct from the spacetime stress tensor.

These are paper-normalized **finite-size OPE estimates** at N=10. No
continuum extrapolation is claimed. SSS, STT and TTT still lack calibrated
local singlet/tensor primary insertions and 2-point conventions; no values
were inferred from bare matrix elements.

## Resource use and files

All stages ran on example-node-384-3, separate from N10/KK/N11/L3 nodes:

| Job | Work | elapsed | peak process RSS | request |
| --- | --- | ---: | ---: | --- |
| 2926 | segment checkpoint | 19.79 s | 0.997 GiB | 32 cores / 128 GiB |
| 2927 | L0/L1 eigenvectors and residuals | 104.99 s | 6.15 GiB | 64 cores / 192 GiB |
| 2931 | Γ² matrix elements | 22.22 s | 2.57 GiB | 32 cores / 96 GiB |
| 2933 | parity audit | 4.78 s | 0.67 GiB | 8 cores / 32 GiB |

Local archive:
`X:/research/fuzzy sphere计算优化/ope_route/results/n10_half_weight11`
contains the full segment and both L-block checkpoint directories, each with
its SHA/index receipts; `paper_phi_phi_J.csv` (SHA-256
`8886dad5f50aabc58c9ded092321484dc77fea9c0d6755964f16f005aee392f1`),
`parity_weight11.csv` (SHA-256
`184d866cf452d906d68c9cc17884b0f1cb791fb1c433ac1f9f7cc34761579b0a`),
and `stages.tsv`. The cluster originals remain in the independent output root.
`archive.sha256` lists and verifies every local payload, index, OPE receipt,
parity table and stage log.
The 84-edge density atlas remains unchanged with SHA-256
`efcc8bd2cd4928d58a95047ced2dce5d1d4b1423cfb88155fd63947336b2e84a`.

Production source SHA-256: `half_sector_probe.jl`
`18ac857f2541ff40df6d0fb197aadbb372529e0dbbbd7fe1d8decea3150c26cc`;
`half_sector_n10.jl`
`8c0a077340238efe64e110146f3390b82fb38eb08490d5574461eacacd3984d2`.
