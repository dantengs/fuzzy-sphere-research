# Frozen-package A/B small gates: cluster-example Job 3011

Job 3011 ran on `example-node-256-0` from 2026-09-26 10:25:02 to
10:27:08 UTC. Each A/B variant was a fresh Julia 1.11.7 process with four
Julia threads and one BLAS thread. A and B used the same frozen package
source tree SHA-256 `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`,
runner SHA-256 `83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf`,
and harness SHA-256 `d5cd0c4a0953e289a2b19b249fe3bba24305aef11f5236a3a5ce1e60795f969e`.

| Block | D | Hψ max abs / relative L2 | C2ψ max abs / relative L2 | A/B wall s | A/B observed VmHWM KiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| N4 `(0,0,L0)` | 12 | `2.22e-16 / 1.90e-17` | `4.44e-16 / 9.18e-17` | 14.749 / 14.769 | 641,432 / 601,008 |
| N6 `(0,0,L0)` | 123 | `8.88e-16 / 7.40e-17` | `2.22e-16 / 1.27e-16` | 14.872 / 14.809 | 638,344 / 638,916 |

The comparator rehashed every full `psi.f64`, `hpsi.f64`, and `c2psi.f64`
file and confirmed exact A/B input-vector SHA equality. Both full-vector
action comparisons pass the `1e-11` tolerance. The N4 segment payload SHA
was `41464d59e1c4941e7575e1cb1dec6703106f6e1b95cb9c794c9e74569dfe7f27`;
N6 was `4cdfd34212ac702b94c0e7cd84e8ab4eb7d26a7003915650bfded7be8d0de5b5`.
The observed small-block RSS changes are dominated by process and JIT
effects and are not used as N11 memory estimates.

The job stdout reached `UTC_END`; stderr contains only the frozen package's
normal operator-build messages and one initial precompile notice. Local
copies of the complete receipts, vectors, segment checkpoints, stage logs,
comparisons, and Slurm logs are in `results/`. The separate tiled-package
upload initially failed automatic review; after explicit user approval, its
N4/N6 gate and the N11 C comparison completed. See the later reports.
