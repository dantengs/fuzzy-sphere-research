# N=8 SO(5) DQCP subgroup-block study

This study uses the pinned four-flavour SO3lver Hamiltonian
`H = H_nn + V0 H_pair` at `N=8`, `V0=-0.8904`, half filling `Ne=16`,
physical `L=2` (`two_L=4`), and two SU(2) segment spins `(sA,sB)=(0,0)`.
The discrete `C` character is **not projected**, and no full SO(5) irrep
label is assigned. Pinned and channel-owned operators load the same
serialized segment basis; the upstream archive remains unchanged.

## Resource preflight

`scripts/estimate_so5_segment.py` counts flavour-neutral, `2Lz=0`
two-flavour configurations. At N=8 its largest segment sector has 390
configurations, so one dense Float64 390×390 matrix has 1.16 MiB of
element storage. The unprojected neutral half-filling tensor-product
upper bound is 293,670 states; this is not the target block dimension.

Pinned basis-only job 2813 used four cores, 8 GiB, and a ten-minute cap.
It built all three segment Casimir spaces, then selected `(0,0)` for
`L=2`. The spin-zero segment dimensions are 384 each. The target
composite dimension is **14,700**, with 301 coupling channels, 17
composite sectors, and maximum channel dimension 324. Fresh segment
basis construction took 5.012 s and reached 0.522 GiB process HWM;
composite construction took 0.190 s and ended at 0.532 GiB HWM.
The 4.77-MB serialized basis has SHA-256
`9d79dcb3ed2f46261bd195356bf53841188bebc245fe4f115401ed6e6c361e76`.

Pinned operator-only job 2814 used the same four-core, 8-GiB cap and
reloaded that basis. Segment operator construction took 0.927 s
(mean process CPU/wall 1.43 cores); composite operator construction took
1.759 s (3.70 cores), with 234 connectivity pairs. The composite
operator's `Base.summarysize` was 7.37 MiB and the process HWM after
assembly was 0.666 GiB. These measurements made the subsequent
64-core/16-GiB/20-minute paired run proportionate. In the full run,
the `segment_basis` stage measures **deserialization**, so the fresh
basis time and RSS above must be used for cold setup.

## Paired physics check and contended timing

Job 2823 ran pinned then channel-owned isolated Julia processes on
`example-node-256-0`, with a single model/operator build per process.
Each process made 100 warm matvec calls at 1, 4, 16, and 64 workers,
then requested 16 eigenpairs using 16 solver workers. Both solvers returned
17 eigenvalues. The pinned ground energy was
`15.865929832657818`; the maximum difference across returned energies
was `8.18e-14`, and the maximum residual was `5.22e-12`.
Exact composite sector IDs, channel pointers, connectivity metadata,
model hash, and serialized basis hash match. Full 14,700-component
matvec outputs at every worker count agree within `2.02e-16` relative.
The loaded composite-operator source hashes are the pinned
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`
and channel-owned
`3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16`.

**The following times are contended diagnostics, not a scaling baseline.**
An independent N=11 segment-memory job 2822 started on the same node at
2026-09-23 18:37:29 (four physical cores, 32 GiB requested). Job 2823
started there at 18:37:37 (64 physical cores, 16 GiB requested), so their
entire paired N=8 run overlapped. Slurm allocated disjoint CPUs, but
shared cache and memory bandwidth can still affect these results.

| Matvec workers | Pinned → channel-owned (ms/call) | Pinned → channel-owned allocated (MiB/call) | Pinned → channel-owned process CPU/wall (cores) |
|---:|---:|---:|---:|
| 1 | 126.570 → 108.539 | 28.821 → 23.032 | 2.01 → 1.63 |
| 4 | 187.269 → 147.290 | 29.190 → 23.065 | 4.04 → 3.87 |
| 16 | 229.380 → 217.047 | 30.629 → 23.184 | 14.38 → 14.34 |
| 64 | 248.463 → 290.683 | 36.257 → 23.538 | 32.19 → 58.64 |

The process CPU/wall ratio includes Julia runtime, GC, and native threads;
it is not a count of useful matvec owners. The 16-worker eigensolve took
55.081 s pinned and 54.402 s channel-owned under contention. The
same-basis physics and allocation results remain valid; the observed
parallel times cannot establish clean speed scaling.

An optional **one-call** owner diagnostic ran only after the candidate's
uninstrumented throughput sweep and eigensolve. It reported 301 active
output owners. In the original owner order, the top ten contributed
about 5.8% of summed owner elapsed time; 64 workers took roughly four
to six owners each, with busy times about 256–275 ms. There is no obvious
single-owner tail in this contended call. A stable descending priority
`incoming_count[isec] × output_range_length` was measured only as a
diagnostic; its one-call timing is **not** a production speed comparison.
No priority reordering has been applied to the channel-owned patch.

## Clean same-node repeat

After job 2822 ended, one scheduler preflight sample reported
`CPUAlloc=0`, `AllocMem=0`, and `IDLE` for the target node. Paired job
2825 ran there from 2026-09-23 18:52:43 to
18:57:58 with the
same 64-physical-core, 16-GiB, 20-minute cap. Periodic `squeue -w`
samples showed only job 2825 on the node; these samples are not an
archived, exhaustive scheduler history. The two isolated processes again
used the same serialized basis and source/model hashes. They returned the
same 17-level endpoint; their maximum energy difference was `4.27e-14`
and maximum residual `5.22e-12`. Across all four complete matvec outputs,
the maximum relative difference is `2.06e-16` and maximum component
difference `4.44e-16`.

| Matvec workers | Clean pinned → channel-owned (ms/call) | Pinned → channel-owned allocated (MiB/call) | Pinned → channel-owned process CPU/wall (cores) |
|---:|---:|---:|---:|
| 1 | 99.686 → 100.793 | 28.821 → 23.032 | 1.64 → 1.76 |
| 4 | 164.212 → 150.096 | 29.190 → 23.065 | 3.79 → 3.86 |
| 16 | 203.764 → 199.862 | 30.629 → 23.184 | 14.39 → 14.26 |
| 64 | 202.287 → 203.437 | 36.257 → 23.538 | 31.32 → 59.05 |

The 16-worker eigensolve took 50.413 s pinned and 49.479 s channel-owned;
it is a different workload from the 64-worker matvec sweep. At this D,
**one worker is fastest for both source variants**. Channel ownership
reduces allocation at every worker count and improves the four-worker
time in this pair, but it does not fix high-core efficiency: 64 workers
are about twice as slow as one, and the two 64-worker variants have
nearly equal time. The candidate's higher 64-worker CPU/wall ratio means
more process CPU was consumed without useful throughput gain. This is
one clean paired run, not a statistical scaling campaign.
The fresh basis preflight's 5.012 s and the operator preflight's
0.927 + 1.759 s are small beside this deliberately repeated sweep
(about 67 s pinned across four worker counts) and the roughly 50-s
16-worker solve. Fresh basis and setup timings include first-call JIT;
the full job's 0.27-s basis stage is deserialization.

The receipts contain both live `VmRSS` samples and `Sys.maxrss()` samples.
At some stages `Sys.maxrss()` is **below** a later live RSS sample, so it
cannot be used alone as a trustworthy continuous peak. The verifier
reports the maximum of every saved live/high-water sample as an
**observed lower bound** on process peak: 1.497 GiB pinned versus
1.442 GiB channel-owned in the clean pair. That process-wide difference
cannot be assigned solely to the matvec buffers or extrapolated to N12.

### Retained payload and owner diagnostic

The clean job scanned retained objects **after operator build and outside
the timed matvec loop**. Pinned and candidate payload counts match exactly.
Categories overlap and must not be summed with either `summarysize` value.

| Retained payload or estimate | MiB |
|---|---:|
| All-Casimir segment `sts` matrices | 2.201 |
| All-Casimir segment `sts1` matrices | 2.139 |
| Segment-operator inner block matrices | 3.145 |
| Segment-operator outer block indices | 0.181 |
| Composite 9j matrices | 1.740 |
| Composite connectivity metadata | 0.013 |
| One 14,700-component Float64 output | 0.112 |
| Pinned 64-worker full-output partials, source estimate | 7.178 |
| Channel 64-worker primary scratch, source estimate | 0.158 |
| `ncv=32` Krylov vector payload | 3.589 |
| `Base.summarysize` selected CompOperator graph | 7.367 |
| `Base.summarysize` all three segment Casimir spaces | 4.582 |

The optional one-call diagnostic ran **after** candidate throughput and
solve. With 64 workers it found 301 active output owners, four to six
owners per worker, busy time 183–197 ms per worker, and only 5.7% of
summed owner time in the ten slowest owners. This is evidence against a
simple owner-count tail. The reverse-index build took 0.039 ms in that
diagnostic call. A stable descending
`incoming_count[isec] × output_range_length` order was also tried once
with instrumentation; its 225-ms wall versus 197 ms for original order
is **not** a production throughput comparison. Its estimated top ten
owners overlap only three of the measured slowest ten (log-scale
estimate/time Pearson correlation about 0.63). No production priority
reordering was made.

Raw clean receipts are `results/so5_n8_l2_s0s0_{pinned,channel}_clean.toml`.
Run `python scripts/verify_so5_n8_l2_results.py` with Python 3.11+ to
recheck preflight dimensions, exact source/model/basis hashes, metadata,
all 17 energies/residuals, and all four full-vector matvec comparisons.
N=8 segment RSS cannot be extrapolated to N=12, where the dense-sector
size grows sharply.

The in-repository independent Exact-L DQCP slice rejects `L>0`;
archived N=8 Exact-L/compact records target different `L` and/or
discrete sectors. They are not a matched oracle for this exact
`L=2`, `(sA,sB)=(0,0)`, C-unprojected block. The pinned-versus-patched
same-basis comparison is the physics regression used here.
