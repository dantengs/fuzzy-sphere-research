# N=10 L=3 KK target spectrum: completed run

Freeze base: `541543104f00677adcaebbd1adfd61806df92130`.
Work branch: `codex/zhou-l3`. All production jobs ran on
`example-node-384-1`, with 64 physical cores bound, one exclusive node, and
separate checkpoint roots under
`/nfs/work/researcher/Zhou_v0.0.3_l3_20260924/checkpoints/`.

The selected targets are in
`results/L3_SELECTION_20260924.tsv`（原路径 `results/L3_SELECTION_20260924.tsv`）,
SHA-256 `75d1cf935c230b952b6661e37692cffe8e0fe1e6ff78a3c8953d299bd2f6fe42`.
The detailed all-candidate and 22-group guard audit is
`results/L3_SELECTION_20260924.json`（原路径 `results/L3_SELECTION_20260924.json`）,
SHA-256 `a4662c472aaf9fb04fa031b59c09753aed3cb57be1b292824fa791c584898c12`.
The TSV contains each selected root, requested state count, eigensystem and
`result_h` payload SHA-256, exact block dimension, actual returned state
count, maximum H/C2 residuals, and `guard_status=PASS`. The index builder
also checked both eigensystem index and segment payload digests.

| `(sA,sB)` | Exact `D` | Root `nev` | Returned `k` | Required C2 | Smallest same-C2 guard margin | Max `||Hψ-Eψ||` | Max C2 residual |
|:--|--:|--:|--:|:--|--:|--:|--:|
| `(0,0)` | 1,048,210 | 32 | 33 | 0, 2, 5, 9 | 0.352161 | 8.10e-9 | 1.26e-8 |
| `(0,1)` | 1,660,378 | 48 | 51 | 3, 6, 10 | 0.479048 | 4.74e-10 | 1.29e-9 |
| `(0,2)` | 735,155 | 32 | 32 | 8, 12 | 0.005411 | 7.47e-9 | 8.53e-9 |
| `(1,1)` | 2,624,986 | 32 | 36 | 5, 6, 8, 9, 10 | 0.253939 | 3.47e-9 | 3.62e-9 |
| `(1,2)` | 1,170,937 | 48 | 51 | 10, 12, 15 | 0.336918 | 5.30e-9 | 7.53e-9 |
| `(2,2)` | 526,654 | 48 | 50 | 14, 15, 17, 20, 21 | 0.410937 | 6.63e-9 | 3.31e-8 |

The guard margin is the minimum over requested C2 groups of
`highest_saved_same_C2_energy - requested_guard_energy`. Every selected
margin is positive. All selected states pass the `1e-6` gate for H/C2
residuals, C2 quantization error, and norm error. The extra returned states
in some blocks come from the solver's degenerate-boundary handling. The
original `k32` and `k48` checkpoint roots are both retained. The `k64`
fallback was not run.

The N=10 segment-space payload was copied byte for byte from the frozen
solver root, not rebuilt. Its SHA-256 is
`fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87`
in both target roots. The package source fingerprint is
`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`;
the unchanged resume runner SHA-256 is
`83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf`.
The remote runner validated metadata on load and wrote eigensystem and result
checkpoints by same-directory atomic rename. The first `(2,2)` pilot also
confirmed `BuildCompSpace` dimension 526,654 directly; all later block
dimensions match the two exact integer-count methods in `count_l3.py`.

| Slurm job | Scope | Wall time | Peak RSS (KiB) | Exit |
|--:|:--|--:|--:|:--|
| 2924 | `(2,2)` k32 pilot | 2:28.01 | 5,134,712 | 0 |
| 2928 | Other five k32 blocks | 14:23.82 | 12,438,924 | 0 |
| 2930 | `(2,2)` k48 | 2:26.69 | 5,346,548 | 0 |
| 2935 | `(0,1),(1,2)` k48 | 7:19.35 | 12,142,984 | 0 |

Job 2923 attempted the Xeon-only 96-core launcher and stopped at its affinity
preflight before eigensolving. Job 2924 used the EPYC-specific 64-core launcher.
The four successful jobs' `/usr/bin/time -v` receipts are copied into
`results/`. No old checkpoint or frozen-source file was overwritten.

The old KK construction retains target eigenstates with energy below a source
energy. The full target-space image Gram can bound omitted weight, but it
does not replace this energy-filtered projection. The selected L=3 eigensystems
are therefore the finite-energy target inputs for that construction. The
`(0,0)` and `(1,1)` C2=14 directions lack a common existing L1/L2 window;
L=3 alone does not fix those directions.
