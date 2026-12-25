# Isolated SO(5) segment eigensolve memory experiment

This branch tests one source change to the pinned FuzzifiED 2.0.1
`BuildSegSpaces` path: `patches/seg_space_eigen_inplace.patch` replaces
`eigen(Hermitian(Matrix(l2c2_mat)))` with
`eigen!(Hermitian(Matrix(l2c2_mat)))`. The sparse operator and its dense
materialization are unchanged. The full eigenspectrum is still computed;
`nst_max` is never used to truncate states. The separate `BuildSegSpace`
method is unchanged. The tracked upstream archive has SHA-256
`f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`
and was not modified. The patch was applied only to a separate deployment
copy on cluster-example. The loaded `seg_space.jl` hashes were
`6668661874d7328770a88ab73280224cb39dd0056dc93b3640fd18145f2579f2`
(pinned) and
`1abb559f13ea0227b602ac3aa8f7f36f1acc6e142a284fcb4bf29a36db92234d`
(in-place).

## Workload and checks

`scripts/benchmark_so5_segment_sector.jl` uses the upstream SO(5) DQCP
two-flavour `GetNeQNDiag`, `GetLz2QNDiag`, `GetFlavQNDiag`, `GetLzLpTerms`,
and SU(2) `GetC2Terms`. It selects one `(Ne,2Lz,flavour charge)` sector:
`(10,0,0)` for both N=10 and N=11. At odd N=11, this is one of the two
equal-flavour sectors adjacent to half segment filling; `Ne=11` cannot
have flavour charge zero. It asks `BuildSegSpaces` for all three C₂ targets
`0,2,6` in one call. As in the upstream implementation, there is **one
full eigensolve per diagonal-QN sector**, followed by sorting/filtering
for the three C₂ spaces.

The harness measures the segment-basis call separately from diagnostics.
`@timed` reports Julia allocations and elapsed time; live RSS and process
high-water RSS are read from `/proc/self/status` immediately before and
after each stage. High-water is cumulative from process start, and neither
RSS field isolates the dense eigensolver. Both source variants ran as
separate processes on one node with Julia 1.11.7, four Julia threads, one
BLAS thread, and the same pinned manifest. `scripts/submit_so5_segment_sector.sbatch`
requests 32 GiB and one hour. The full-spectrum check independently
rebuilds the operator and solves it **after** the timed segment-basis stage;
its allocations and peak do not enter the segment-stage numbers below.

The receipts record the sector basis dimension, sparse operator nonzeros,
the theoretical bytes in one dense Float64 square, retained rank by C₂,
and L multiplicities. The candidate compares the complete eigenvalue
multiset and, for every `(L,C₂)` block, the gauge-aware residual
`||V − U(U†V)||/||V||` against the pinned serialized basis. Both runs check
orthonormality, `L²` and C₂ eigenstate residuals, and the stored M=1
image against `L⁺` applied to the M=0 states. The serialized bases remain
on cluster-example; only small TOML receipts are tracked here. Run
`python scripts/verify_so5_segment_sector.py 10 11` to recheck them.

## Observations

| N | Raw sector dimension | Sparse nonzeros | Retained C₂ ranks (0,2,6) | One dense square (GiB) | Segment Julia allocation pinned → in-place (GiB) | Post-segment process HWM pinned → in-place (GiB) | Segment time pinned → in-place (s) |
|---:|---:|---:|---|---:|---:|---:|---:|
| 10 | 3,656 | 58,568 | 1,064 / 1,692 / 755 | 0.09959 | 1.188 → 1.088 | 0.917 → 0.910 | 12.931 → 12.856 |
| 11 | 10,762 | 203,052 | 2,958 / 4,868 / 2,397 | 0.86293 | 7.266 → 6.402 | 4.360 → 4.347 | 190.702 → 188.231 |

The precise Julia allocation reductions were 107,342,208 bytes at N=10
and 926,965,344 bytes at N=11, within 0.4% and 0.05% respectively of
one dense square's 106,930,688 and 926,565,152-byte payload. This is
consistent with `eigen!` avoiding one full dense copy. The observed
post-stage process HWM differences were only 7.7 MiB and 13.3 MiB;
live-after RSS differed by 6.4 MiB and 15.6 MiB. These paired runs do
not demonstrate a material whole-process peak reduction or reliable speedup.
The candidate additionally loads the pinned serialized basis and computes
projector overlaps after the segment stage. Its later whole-process HWM
therefore includes extra validation work and is not a fair builder metric.

At N=10 and N=11, the full-spectrum maximum absolute eigenvalue
differences were `2.27e-13` and `4.55e-13`. The largest `(L,C₂)` projector
residuals were `1.13e-15` and `1.48e-15`; all ranks and L multiplicities
matched. The largest C₂ residual was below `2.9e-12`, L² residual below
`2.2e-12`, orthonormality error below `1.8e-15`, and M=1 image residual
below `3.0e-17`.

For a downstream check, `scripts/submit_so5_segment_downstream.sbatch`
ran the unchanged SO(5) DQCP N=6 `(s_i,s_j,2L)=(0,0,0)` block after
fresh segment-basis construction under each source. Both completed with
dimension 123 and identical `colptr`, `rowid`, and `idel`. The normalized
matvec relative difference was `1.31e-16`, maximum energy difference
`1.78e-15`, and maximum residual below `4.4e-12`. Its separate receipts
are `results/so5_n6_segment_{pinned,inplace}.toml`.

The N=10 receipt pair was run in Slurm job 2820 while a separate small
DQCP check overlapped part of the run. The N=11 pair was job 2822 on
`example-node-256-0`; the pinned process overlapped job 2823 from
2026-09-23 18:37:37 to 18:43:33, while the candidate ran later. This
limits cross-process elapsed-time and RSS interpretation. Julia allocated
bytes, full spectra, symmetry residuals, and projector checks are the
reproducible evidence from these jobs. No N=12 dense job was attempted:
the central equal-flavour sector alone would require about 10.665 GiB
for one dense Float64 square, before eigenvectors, retained-state copies,
and solver workspace. The patch remains isolated on this branch.

## Reproduce

Extract the tracked archive to `upstream/FuzzifiED.jl` and instantiate
its pinned manifest. Copy that source to a separate package directory,
apply `patches/seg_space_eigen_inplace.patch` there with `patch -p1`, and
leave the pinned source untouched. In the Slurm script, set `ROOT` and
`RUN_DIR` to the corresponding paths and run with `SO3LVER_N=10` or `11`.
The script runs pinned then candidate, serializes the pinned basis outside
the timed stage, and checks the candidate against it. It records the
loaded source-file hash so the patch identity can be verified later.
