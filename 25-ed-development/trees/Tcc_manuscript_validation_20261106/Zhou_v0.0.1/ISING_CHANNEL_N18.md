# N=18 Ising engine check for channel-owned SO3lver matvec

This is an **Ising engine-level** memory and throughput check of
`patches/comp_operator_channel_owned.patch`. It is not an SO(5) DQCP
measurement. The physical block is the pinned upstream Ising benchmark at
`N=18`, `h=3.153`, `V0=4.75`, `V1=1`, Ising even, `L=0`, with no
particle-hole projector. The unshifted ground energy is approximately
`-26.49149552728`, and the block dimension is 217,548.

`scripts/benchmark_ising_channel.jl` follows the unchanged Hamiltonian in
`scripts/run_ising.jl`. It fixes two eigenpairs, `tol=1e-9`, `ncv=20`, one
BLAS thread, and 30 warmed matvecs. The model, archive, loaded
`comp_operator.jl`, and normalized random probe vector are SHA-256 hashed
in each TOML receipt. Stage records include live and high-water RSS.
The model-description hash covers a fixed parameter string; it is **not**
a hash of the constructed Hamiltonian object. The receipt verifier also
asserts the explicit model fields, dimension, energy, and residuals.
Immediately before the matvec loop the script calls `GC.gc()` and samples
live RSS, then times and counts allocations for 30 calls, then samples live
RSS and process high-water again. These readings are process-wide, and
high-water includes prior setup.

## First same-node pair

Slurm job 2809 requested one node, 64 physical cores, 32 GiB, and a
30-minute wall limit. It ran four isolated Julia processes sequentially on
`example-node-256-0`: pinned one worker, channel-owned one worker, pinned 64
workers, channel-owned 64 workers. Each process used the same number of
Julia threads as matvec workers. All four completed within the limit.

| Workers | Operator build pinned → patch (s) | Matvec pinned → patch (ms/call) | Allocated pinned → patch (MiB/call) | Live RSS before pinned → patch (GiB) | Live RSS after pinned → patch (GiB) | Process HWM after matvec pinned → patch (GiB) | Max recorded HWM pinned → patch (GiB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 25.496 → 25.242 | 739.501 → 734.335 | 27.690 → 21.390 | 1.324 → 1.374 | 1.331 → 1.378 | 1.469 → 1.528 | 1.530 → 1.528 |
| 64 | 33.628 → 33.681 | 192.316 → 177.439 | 141.988 → 30.088 | 3.019 → 2.930 | 3.604 → 3.045 | 3.604 → 3.106 | 3.845 → 3.287 |

At 64 workers, allocation fell by about 111.9 MiB per matvec. The removed
full-dimension Float64 worker outputs alone would occupy
`64 × 217548 × 8 / 2^20 = 106.2 MiB`; this is a source-level accounting
comparison, not a separate measurement. In this one sequential pair, the
process high-water after matvec was about 0.498 GiB lower and the largest
recorded high-water about 0.558 GiB lower. The 64-worker matvec time was about 7.7%
lower. At one worker, allocated bytes fell but whole-process RSS did not.

All four receipts report dimension 217,548, the same model SHA-256
`179566c2964f0c2b9540806a9b476228ef384236dbd13ca075a8ad1e44f27294`,
and the same normalized probe-vector SHA-256
`f9350e8b8ad1835fb263d578bcace4f9831cb264c16ff1a813a51dd0cafd2c9b`.
The pinned loaded-source hash was
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`;
the channel-owned hash was
`3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16`.
Within each worker-count pair, both energies agree to at most `1.82e-12`,
and all relative residuals are below `1e-13`. The one-worker warm-output
norms agree exactly; at 64 workers their norms differ slightly because
separate segment diagonalizations can choose different basis gauges.
Raw receipts are `results/ising_n18_{pinned,channel}_t{1,64}.toml`.
Run `python scripts/verify_ising_channel_results.py` with Python 3.11+
from `Zhou_v0.0.1/` to recheck their physics and provenance fields.

The first pinned 64-worker receipt has an inconsistent high-water sequence:
its eigensolve stage records `4,032,084 KiB`, while its later final sample
records `4,025,500 KiB`, lower by `6,584 KiB`. Therefore the table and
verifier use the **maximum of every saved stage, pre/post-matvec, and final
HWM sample** for each process, rather than assuming the final sample is the
peak. This is the largest *recorded* process HWM, not an independently
sampled continuous peak.

## Reversed-order 64-worker audit

The same node was idle and had no allocated Slurm memory before job 2810.
It requested the same 64 physical cores, 32 GiB, and 30-minute limit on
`example-node-256-0`, then ran **channel-owned first, pinned second** in
isolated processes. The same source, model, probe, energy, dimension, and
residual gates passed. Individual observations, still shown pinned → patch:

| Operator build (s) | Matvec (ms/call) | Allocated (MiB/call) | Live RSS before (GiB) | Live RSS after (GiB) | Process HWM after matvec (GiB) | Max recorded HWM (GiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 34.321 → 34.273 | 193.440 → 178.169 | 141.975 → 30.126 | 2.973 → 2.914 | 3.553 → 3.048 | 3.553 → 3.210 | 3.861 → 3.282 |

Raw receipts are `results/ising_n18_{pinned,channel}_t64_reverse.toml`;
the separate batch script is `scripts/submit_ising_channel_n18_reverse.sbatch`.
Both orderings show much lower matvec allocation and a lower maximum
recorded process HWM with channel ownership on this node. The four first
processes and two reverse processes were not simultaneous or statistically
repeated. JIT and other setup costs affect stage times; process RSS includes
Julia runtime and model structures. These paired runs support an Ising
engine-level memory benefit under the tested conditions, without proving
high-core scaling in SO(5) DQCP or across other nodes.
