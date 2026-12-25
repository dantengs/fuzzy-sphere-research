# N11 original versus phase-only: cluster-example Job 3013

Job 3013 ran A and B sequentially as fresh processes on
`example-node-384-4`, with 64 distinct physical cores (32 per socket), one
BLAS thread, and Julia 1.11.7. Both used frozen package source-tree
SHA-256 `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`,
runner SHA-256 `83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf`,
and existing N11 segment payload SHA-256
`1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5`.
The target was `(sA,sB,L)=(1,2,2)` at
`g*=0.9753477137817606`, exact dimension `8,488,658`. A wrote the
normalized input vector, SHA-256
`16a868b2c0bb5d8d57f48dbc40b0d61f4aef9b16f1b8a000f1900ff5473b3ee1`;
B read those exact bytes. Neither process ran an eigensolver.

| Quantity | A original | B phase-only | B/A |
| --- | ---: | ---: | ---: |
| H segment build wall (s) | 566.885 | 566.764 | 0.9998 |
| C2 segment build wall (s) | 842.675 | 842.668 | 1.0000 |
| H+C2 segment wall (s) | 1409.560 | 1409.431 | 0.99991 |
| Harness wall (s) | 1441.563 | 1441.003 | 0.99961 |
| GNU elapsed | 24:10.04 | 24:05.96 | 0.9972 |
| GNU MaxRSS / VmHWM (KiB) | 45,132,308 | 45,579,152 | 1.00990 |

B's peak was **446,844 KiB (436.37 MiB) higher** than A's. The
`release_H_gc` stage took 0.088 s and lowered live RSS from 13,406,892
to 13,063,512 KiB, but the later C2 construction still set the process
peak. This one-pair result provides no peak-memory benefit for
single-process phase-only execution. It does not substitute for the
original whole-run Job 2946 peak, which had a different process history.

The streamed comparator rehashed all six complete Float64 vectors and
accepted B/A:

| Action | Full entries | Maximum absolute difference | Relative L2 difference |
| --- | ---: | ---: | ---: |
| Hψ | 8,488,658 | `3.46945e-17` | `1.48385e-16` |
| C2ψ | 8,488,658 | `1.38778e-17` | `3.40338e-16` |

Both GNU time runs exited zero; Job 3013 printed `UTC_END` after the
comparison. Compact receipts and stage/Slurm logs are saved under
`results/n11_ab_3013/`. The full vector files remain in the isolated
cluster-example run directory for the tiled C and optional B2 comparisons.
