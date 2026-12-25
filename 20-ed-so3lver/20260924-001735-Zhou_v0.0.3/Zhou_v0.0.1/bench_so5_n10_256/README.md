# N=10 SO(5) DQCP, single-block 256-core matvec experiment

Job 2855 completed on an exclusive 256-physical-core EPYC 9755 node.
The restartable N=10 spectrum job was not running during this measurement.
The original Job 2833 log fixes the largest block at
`(s_A,s_B,L)=(1,1,2)`, composite dimension `1,934,848`, 692 composite
channels, and 21 composite sectors. The model is the original four-flavour
SO3lver `N=10`, `Ne=20`, `U=1`, `g=0.9437` Hamiltonian
`H=H_nn-g H_pair`. No `C` character projection is applied.

## What is frozen and measured

`benchmark_n10_matvec.jl` constructs only this block, once. It uses the
output-channel-owned `CompOperator` implementation from the verified v0.0.2
patch or the identical method in the integrated v0.0.3 package. The loaded
`comp_operator.jl` SHA-256 must equal `SO5_EXPECT_COMP_SHA`; the script also
checks for the output owner path. The method source in the earlier verified
v0.0.2 package has SHA-256
`3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16`.
If integration changes the file, inspect and pin the new hash before running.

The same `CompOperator` object and a fixed normalized Float64 probe vector
are used for every worker count. The vector SHA-256, operator coefficient
SHA-256, source SHA-256, block shape, connectivity count, and object identity
are saved to the receipt. The script verifies coefficients did not change.
It computes a complete 1-worker reference output, then checks the full
1,934,848-component output after each timed batch with both relative norm and
maximum component error at `1e-10`. Reduction order can change low bits, so
exact output hashes across worker counts are diagnostic only.

The sweep is `1,8,16,32,64,128,256`, followed by the reverse order. Each
count receives one untimed warm call and two timed batches of three calls
each. That is 50 matvecs total, including the reference. The build, all warm
calls, and explicit pre-batch GC are outside the timed batches. There is no
eigensolve and no repeated operator build. Receipts are replaced atomically
after each stage and batch, preserving partial measurements if the job fails.

Each batch records wall time, Julia allocated bytes, GC time, process CPU
time divided by wall time (mean busy cores), and Linux `VmRSS`/`VmHWM`
before and after. It also records the number of active output owner tasks,
actual connectivity work items, and the number of tasks spawned for each
requested worker count. A worker here is one Julia Task, which runs on one
Julia thread at a time. With BLAS fixed to one thread, a single worker does
not execute on multiple physical cores at once. Process CPU/wall includes
runtime and GC overhead; it measures consumption, not useful arithmetic
efficiency. The script does not instrument individual owner durations inside
the timed method.

## Resource estimate and run preparation

One Float64 output has 14.762 MiB of element storage. The original
full-output-partial method would allocate 3.690 GiB of partial output arrays
at 256 workers (1.384 GiB at 96). The candidate allocates one full output
and one scratch vector per spawned worker. Its 256-worker primary scratch
estimate is calculated from the measured maximum channel length and saved in
the receipt. These figures exclude segment bases, matrices, Julia metadata,
temporary allocations, and GC overhead. Job 2833 reached 16.8 GiB HWM on
96 Xeon cores; this is context, not a reliable bound for the 256-thread
EPYC process. The prepared Slurm job requests the entire 256-physical-core,
roughly 376-GiB EPYC 9755 node to avoid co-tenancy during scaling timings.

Stage this directory on the cluster and set these environment variables
before submitting the prepared sbatch file:

```bash
export SO5_BENCH_DIR=/nfs/work/researcher/<benchmark-directory>
export SO5_PACKAGE_DIR=/nfs/work/researcher/<integrated-v0.0.3-FuzzifiED.jl>
export SO5_DEPOT_PATH=/nfs/work/researcher/<depot>:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export SO5_EXPECT_COMP_SHA=<verified-sha256-of-comp_operator.jl>
# Optional, only if a compatible full N=10 segment basis has been checkpointed:
export SO5_BASIS_INPUT=/nfs/work/researcher/<basis-checkpoint>
# After coordination: sbatch submit_n10_matvec_256.sbatch
```

The node selector in the sbatch file is `example-node-384-4`; change it only
after confirming another target has 256 physical cores. The affinity
launcher verifies 256 distinct cores and binds Julia to one logical CPU per
physical core. The experiment uses Julia 1.11.7 and sets BLAS/OMP to one
thread. `SO5_BUILD_WORKERS=16` limits build methods that honor
`FuzzifiED.NumThreads`; it does not limit every upstream `Threads.@threads`
loop. Use the integrated terms-generation fix for a 256-Julia-thread process.

After completion:

```bash
python3 verify_n10_matvec.py receipt-<jobid>.toml
```

Report both passes, as well as their median, before making scaling claims.
A reduction in allocated bytes or use of 256 physical cores does not by
itself establish lower wall time. The test answers whether this particular
N=10 block scales under the current output-channel granularity.

## Job 2855 result

The node allocated `cpu=512,mem=376000M` under Slurm; the launcher bound
Julia to 256 distinct physical cores, 128 per socket. The combined
channel-owned matvec and assembly-cap source SHA-256 was
`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`.
The frozen H block had D=1,934,848, 692 output channels, and 332
connectivity work items. Every complete output vector agreed with the
one-worker reference at the verifier's tolerance. The table is the median
of the forward and reverse worker-count passes; each pass timed three
warm calls at each count.

| Workers | ms per Hx | Speedup vs 1 | MiB allocated per Hx | Mean process CPU cores |
|---:|---:|---:|---:|---:|
| 1 | 4301.03 | 1.00 | 106.70 | 1.10 |
| 8 | 616.83 | 6.97 | 111.01 | 9.40 |
| 16 | 338.01 | 12.72 | 116.26 | 17.70 |
| 32 | 197.27 | 21.80 | 125.22 | 32.88 |
| 64 | **183.45** | **23.45** | 141.90 | 57.94 |
| 128 | 195.20 | 22.03 | 167.06 | 71.91 |
| 256 | 201.05 | 21.39 | 196.09 | 76.24 |

64 workers were fastest in this fixed block. 256 workers consumed more
CPU time and ran about 9.6% slower per Hx than 64. The measurement does
not isolate whether task granularity, memory traffic, NUMA placement,
or another factor causes this plateau. GNU time recorded a process peak
of 4,721,456 KiB (4.503 GiB) and 3:18.26 total wall time. This job built
only one block and did no eigensolve; do not compare its whole-process peak
directly to the 18-block original Job 2833.

The remote cluster's default Python lacks `tomllib`, so the receipt was
copied to this workspace and verified with local Python 3.14 using
`python verify_n10_matvec.py receipt-2855.toml`. The raw receipt,
stdout/stderr, and GNU time record are saved beside this README.
