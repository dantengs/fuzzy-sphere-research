# C2=14 KK target-window closure at N=10

The frozen N=10 source eigensystems remain unchanged. In the two affected
`(sA,sB)` pairs, the highest saved C2=14 L2 source energy is
`22.74320805678366`. The historical `project_channel` code retains only
target states with `Et < Es - 1e-10` and requires the **global** lowest-spectrum
target frontier to exceed the source energy. A same-C2 target above the source
is not required for a certified lower-energy projection if the global
lowest-spectrum frontier and boundary gap are positive.

The original k32 frontiers already close L1 `(0,0)` and `(1,1)`, and L2
`(0,0)`. Only L2 `(1,1)` ended exactly at the highest source energy and needed
more target states. No L1 or L3 block was recomputed. The new `s1_s1_L2`
eigensystem is used only as a **target**; the C2=14 source vectors remain the
frozen k32 states.

| Pair, L2 target | Root | Exact `D` | Requested `nev` | Returned `k` | Global frontier | Last internal gap | Max H residual | Max C2 residual |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| `(0,0)` | frozen k32 | 773,826 | 32 | 33 | 22.812919762544773 | 0.05364485526619 | 7.05e-9 | 2.35e-8 |
| `(1,1)` | new k48 | 1,934,848 | 48 | 55 | 23.562429615959303 | 0.00597388552925 | 9.96e-9 | 2.55e-8 |

The frozen `(0,0)` frontier exceeds the source by `0.06971170576111`.
The new `(1,1)` frontier exceeds the source by `0.81922155917564`, and also
passes the additional `0.1` energy guard. All H/C2 residuals, C2
quantization errors, and norm errors are below `1e-6`. Both eigensystem,
eigensystem-index, result, and segment checkpoint SHA-256 digests were checked
before publication.

The two-line, 11-column selection is
`results/L2_C2_14_SELECTION_20260924.tsv`（原路径 `results/L2_C2_14_SELECTION_20260924.tsv`）,
SHA-256 `9bd7305cbb369d1c50cc38953761cccd56f7cfe776ea1854afb174b3364289db`.
Its detailed audit is
`results/L2_C2_14_SELECTION_20260924.json`（原路径 `results/L2_C2_14_SELECTION_20260924.json`）,
SHA-256 `93c7a2b7a3ab4efcbea79417dbfeb065f7134d2213b610d626c9d97250c2363e`.
Each selected row binds the exact target root, eigensystem/result payload
digests, common segment-space digest, dimension, returned state count and
maximum residuals. `guard_status=PASS` is fail-closed.

The new independent root is
`/nfs/work/researcher/Zhou_v0.0.3_kk_l2_s11_20260924/checkpoints/n10_g0p9437_k48_L2S11`.
Its segment payload SHA-256 is identical to the frozen k32 root:
`fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87`.
It used the unchanged pinned runner SHA-256
`83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf`
and package-source fingerprint
`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`.
The runner wrote the new eigensystem and H/C2 result as atomic, immutable
checkpoints. The frozen root and prior L3 k32/k48 roots were retained.

Slurm Job 2939 ran only `s1_s1_L2` on `example-node-384-1`, pinned to 64 physical
cores on an exclusive node. `/usr/bin/time -v` recorded exit status 0,
wall time 4:49.75 and peak RSS 11,963,140 KiB. The small time receipt is
archived at `results/l2-s11-k48-time-2939.txt`（原路径 `results/l2-s11-k48-time-2939.txt`）.
The deployed Slurm script SHA-256 was
`de9fba558f6c774f5c1797dd636771126ac95be59476ad4d0af5b03a15ee642b`.
