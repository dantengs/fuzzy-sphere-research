# Default-width A/B/C small gate: cluster-example Job 3017

Job 3017 ran sequential fresh processes on `example-node-256-0`, ending
2026-09-26 10:36:50 UTC. A and B used frozen package source-tree SHA-256
`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`;
C used copied tiled package source-tree SHA-256
`8f161689bcca6482b9af367de8a1d6520bf78e851eb778bee338df57e9a8ad67`.
Every variant used harness SHA-256
`d5cd0c4a0953e289a2b19b249fe3bba24305aef11f5236a3a5ce1e60795f969e`,
four Julia threads, one BLAS thread, one segment checkpoint per N, and the
same exact serialized `psi.f64` bytes within each N.

| Block | D | Comparison | Hψ max abs / relative L2 | C2ψ max abs / relative L2 |
| --- | ---: | --- | ---: | ---: |
| N4 `(0,0,L0)` | 12 | B/A | `8.88e-16 / 7.66e-17` | `4.44e-16 / 1.05e-16` |
| N4 `(0,0,L0)` | 12 | C/A | `4.44e-16 / 6.01e-17` | `8.88e-16 / 2.36e-16` |
| N6 `(0,0,L0)` | 123 | B/A | `8.88e-16 / 4.75e-17` | `3.33e-16 / 1.24e-16` |
| N6 `(0,0,L0)` | 123 | C/A | `1.78e-15 / 1.65e-16` | `4.44e-16 / 2.55e-16` |

The comparator rehashed all full input/output vectors and accepted both
N4 and N6 at its `1e-11` relative threshold. Its exact receipts and
Slurm logs are copied under `results/abc_3017/`. This gate checks the
default tiled builder width 32; the separate direct tile gates checked
reduced operators and spectra at N4/N6. N11 A/B/C results are distinct
from these small gates.

Later source audit found that this C package also differed from production
in `comp_operator.jl`. The small gate remains a full-action numerical
check; it is not the final single-file source-isolation gate. A corrected
package and fresh N4/N6 gate are pending.
