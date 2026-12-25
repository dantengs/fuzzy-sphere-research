# Tiled SO3lver segment operator: isolated N4/N6 gates

The only source change relative to pinned upstream archive
`FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz`
(SHA-256 `f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`)
is `vendor/FuzzifiED.jl/src/so3lver/core/seg_operator.jl`
(SHA-256 `e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36`).
The pinned source and frozen Zhou_v0.0.3 worktree were not edited.

The builder adds `tile_width::Int=32` to `BuildSegOperator` and
`BuildSegOperators`. For each input angular-momentum channel it multiplies
tiles of the segment basis, projects each product into the final reduced
blocks, and uses the original `m=1` source basis and CG normalization for
zero-CG blocks. The `full_mat=true` path still materializes a dense OpMat.

For the production `Float64` sparse path, the two explicit tile buffers have
payload at most `8 * tile_width * (input_Fock_dim + output_Fock_dim)` bytes per
active component. This excludes the retained reduced blocks, sparse OpMat,
the original basis, allocator effects, and BLAS/Fortran workspaces. It is a
theoretical payload bound, not a measured RSS bound.

The approved payload archive is `tile_payload.tar.gz` (SHA-256
`be747e41451ef626fedfc995bde69a3c6e4d4e15a034f6eb0f7ac5a0b24a6210`),
staged at `/nfs/work/researcher/tile_segment_n11_20260926/` on cluster-example. The
remote package also contains a copied pinned production `Manifest.toml`
(SHA-256 `df350711048eb7b6151a900f2bdcc5a1b2482962b6128b0a67c8a013eac282a4`)
to resolve dependencies. The `.jl` source tree remains unchanged by this
manifest copy. Gate script SHA-256:
`b566f9762732adc80caa33b579aeb804be6dbfa85f23d297483d0c5fa2a5e2a4`.

| Slurm job | N | Width | Populated H / C2 reduced blocks | Zero-CG H / C2 | Max reduced abs H / C2 | Max full action relative L2 | Max eigenvalue abs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3014 | 4 | 3 | 90 / 90 | 19 / 23 | 2.22e-16 / 2.22e-16 | 0 | 0 |
| 3015 | 6 | 3 | 1195 / 1511 | 425 / 573 | 4.44e-16 / 1.78e-15 | 1.79e-16 | 5.69e-14 |
| 3016 | 6 | 32 | 1195 / 1511 | 425 / 573 | 4.44e-16 / 1.78e-15 | 1.96e-16 | 5.69e-14 |

N4's nonempty composite L1/L2 spaces each had dimension 1. N6's L0/L1/L2
spaces had dimensions 24/82/115. Both H and C2 complete-vector actions and
full Hermitian spectra were compared against the original builder on the
same segment basis. Job 3012 failed before physics because the bare upstream
tar omitted `Manifest.toml`; it is preserved as a pre-physics failure receipt.

Logs are under `/nfs/work/researcher/tile_segment_n11_20260926/results/`:
`gate-n4-3014.out` SHA-256 `b794b9edbc00dd3936a490686ada943ba6da9fc8c8a534e0a3d60bb8a2cd3475`,
`gate-n6-3015.out` SHA-256 `56afe08a1010e65cb9cc7d44a4e50a5cf1e007b017c12a6adabe3f0d0935e482`,
and `gate-n6-w32-3016.out` SHA-256
`40e974f557ca67ddb20bf619c37726ceef6e8eba3404692d18e8c5b9a00df1e0`.

## Corrected production-matched package

The original staged tile package above came directly from the pinned upstream
tar. The N11 production package has a separately modified
`comp_operator.jl` (SHA-256
`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`),
whereas the tar copy had SHA-256
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`.
Consequently the first staged package is unsuitable for a controlled N11
performance comparison.

A second isolated remote package at
`/nfs/work/researcher/tile_segment_n11_corrected_20260926/FuzzifiED.jl` was copied
from the frozen production package, then only `seg_operator.jl` was replaced
with the tiled file (SHA-256 `e27ce6de...21cd36`). A complete `diff -qr` of
production and candidate `src` directories reports exactly that one file.
The corrected `comp_operator.jl` matches production at SHA-256
`192f119b...af9e0da`; Manifest and Project hashes are respectively
`df350711...eac282a4` and `e49eefa4...e4d45fb955`. The frozen runner's
relative-path:SHA aggregation over 39 `.jl` files yields source-tree SHA-256
`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`
for production and
`e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1`
for the corrected tile package.

The same direct N4/N6 gate passed with the corrected package:

| Slurm job | N | Width | Populated H / C2 reduced blocks | Zero-CG H / C2 | Max reduced abs H / C2 | Max full action relative L2 | Max eigenvalue abs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3023 | 4 | 3 | 90 / 90 | 19 / 23 | 4.44e-16 / 4.44e-16 | 0 | 0 |
| 3024 | 6 | 3 | 1195 / 1511 | 425 / 573 | 4.44e-16 / 1.78e-15 | 1.79e-16 | 5.69e-14 |
| 3025 | 6 | 32 | 1195 / 1511 | 425 / 573 | 4.44e-16 / 1.78e-15 | 1.96e-16 | 5.69e-14 |

Corrected log SHA-256 values are `a0a3a7eb8ae35d79fd32463877172ffb853e6ba7dbffddcc109eaef779d35e9c`
(`gate-n4-3023.out`), `56afe08a1010e65cb9cc7d44a4e50a5cf1e007b017c12a6adabe3f0d0935e482`
(`gate-n6-w3-3024.out`), and
`40e974f557ca67ddb20bf619c37726ceef6e8eba3404692d18e8c5b9a00df1e0`
(`gate-n6-w32-3025.out`).

No controlled N11 corrected tiled run or speedup claim is included here. N11
requires sequential same-node production versus corrected-tile build and
full-vector receipts, with root approval before starting the corrected run.
