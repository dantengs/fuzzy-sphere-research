# SO3lver SO(5) DQCP small-block benchmark

`scripts/benchmark_so5_dqcp.jl` follows the Hamiltonian, quantum numbers,
Casimir selection, and two-segment construction in pinned upstream
`examples/so3lver/so5_dqcp_spectrum.jl`. It runs one specified `(s_i,s_j,2L)`
block instead of the example's full block sweep. The default is `N=4`,
`(s_i,s_j)=(0,0)`, `2L=0`, and two eigenpairs. It builds the same three
segment-Casimir spaces as the upstream example, then selects one pair.

The output TOML records separate model setup, segment basis, composite basis,
segment operator, composite operator, matvec, and eigensolve timings. It also
times repeated composite-operator builds after the first build compiles. Each
stage also records Julia allocated bytes and the process high-water RSS in
bytes via `Sys.maxrss()`. This RSS value is cumulative from process start and
must not be interpreted as the live memory attributable to that stage.
The matvec loop is warmed once before timing. The entire matvec output is
saved for dimensions up to 50,000; this enables a numerical comparison with a
second run. The larger-block output records a SHA-256 and norm instead.

## Reproduce

Extract the tracked archive into `upstream/` and name the extracted directory
`FuzzifiED.jl`. Keep the archive unchanged. Copy `Manifest.cluster.toml` to
`upstream/FuzzifiED.jl/Manifest.toml`, instantiate the pinned Julia 1.11.7
project, and run from `Zhou_v0.0.1/`:

```bash
JULIA_NUM_THREADS=4 SO3LVER_BLAS_THREADS=1 SO3LVER_NPROBE=10 \
  julia --project=upstream/FuzzifiED.jl \
  scripts/benchmark_so5_dqcp.jl results/so5_n4_s0_s0_l0_baseline.toml 4 0 0 0 2
```

For a candidate, copy the extracted source to a separate directory and apply
`patches/comp_operator_idel_stack.patch` there. Point `--project` and
`SO3LVER_SOURCE` to that copy; `SO3LVER_ROOT` still points to this directory
for the unchanged archive check. The source check prevents silently loading
a different package. On the pinned run, set `SO3LVER_BASIS_OUTPUT` to save
the segment basis. Reuse that file through `SO3LVER_BASIS_INPUT` on the
candidate run and give the baseline TOML as the last positional argument.
This basis reuse is necessary because separate diagonalizations can choose
different vectors within degenerate subspaces. The script then checks the
composite dimension, `colptr`, `rowid`, and `idel` ordering exactly, all
matvec components to `rtol=atol=1e-10`, and energies to
`rtol=atol=1e-8`. Compare the two TOMLs' stage
`process_peak_rss_bytes` and `matvec_seconds_each` on the same host, Julia
version, thread counts, and workload. An optimization should also keep
residuals small. The benchmark itself never alters the pinned archive.

The included `results/so5_n6_basis.bin` and `results/so5_n7_basis.bin` are
Julia 1.11.7 serialized bases from the pinned source, used in the recorded
same-basis comparisons. Set `SO3LVER_OPERATOR_REBUILDS=200` to reproduce
the warmed build metric. This metric omits log output and includes ordinary
Julia allocation/GC time. The first build stage still includes JIT.
Each new receipt records SHA-256 for any segment-basis input and output,
plus the SHA-256 of the file defining the loaded `BuildCompOperator` methods.
When a reference TOML is supplied, the script checks that its basis-output
hash equals the candidate's basis-input hash. The source path is checked
against Julia's loaded method locations before its file is hashed.

For other blocks the positional arguments are `output N spin1 spin2 2L nev
[reference.toml]`. Spins are integer values 0, 1, or 2 as in upstream.
`N>6` requires `SO3LVER_ALLOW_LARGE=1` to avoid an unintended large run.

## Results (2026-09-23)

The archive SHA-256 matches the pinned README value
`f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`.
The Windows host could not instantiate the exact dependency set because its
local depots lacked TupleTools 1.6.1 and the proxy refused Julia registry
downloads (`SEC_E_NO_CREDENTIALS`). Measurements therefore ran on cluster-example
with Julia 1.11.7, the pinned project manifest and source, four Julia
threads, one BLAS thread, and 16 GiB allocated to each small job. The archive
and original extracted source were left unchanged.

The following pinned-source measurements build the segment basis afresh.
Seconds for each setup stage include JIT compilation. Matvec is a mean of
ten repetitions after one warm call. Peak RSS is process high-water after
eigensolve.

| N | Block dimension | Segment basis (s) | Composite basis (s) | Segment op (s) | Composite op (s) | Matvec (ms) | Eigensolve (s) | Peak RSS (GiB) | Lowest energy |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 12 | 4.814 | 0.183 | 0.675 | 1.513 | 0.114 | 6.426 | 0.668 | 4.6392939193 |
| 6 | 123 | 4.819 | 0.182 | 0.687 | 1.466 | 0.549 | 6.569 | 0.687 | 7.9027000422 |
| 7 | 586 | 4.784 | 0.198 | 0.702 | 1.512 | 1.565 | 7.318 | 0.726 | 9.5474324532 |

The comparison below uses the **same serialized segment basis** for each
pair and 200 logging-free rebuilds. At N=7 the baseline built and saved the
basis; the candidate loaded it. At N=6 both runs loaded the included pinned
basis. `D` is the composite dimension; `k` is the number of connectivity
pairs across decomposition channels. Differences are candidate minus pinned.

| N | D | k | Build mean pinned → patch (ms) | Allocated pinned → patch (MB/build) | Matvec pinned → patch (ms) | Peak RSS pinned → patch (GiB) | Matvec relative difference | Max energy difference |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 123 | 152 | 3.647 → 3.499 | 4.958 → 4.939 | 0.557 → 0.551 | 0.748 → 0.785 | 1.31e-16 | 1.78e-14 |
| 7 | 586 | 191 | 9.361 → 9.114 | 13.270 → 13.244 | 1.580 → 1.558 | 0.815 → 0.816 | 1.35e-16 | 1.42e-14 |

`colptr`, `rowid`, and `idel` match exactly at both sizes, and both candidate
runs completed the energy and residual checks. This is a small build-time
gain **observed in this single pair of runs** (about 4% at N=6 and 3% at
N=7), with about 0.2–0.4% fewer allocated bytes per build. The
separate-process high-water RSS does **not** show a memory improvement.
Matvec throughput is unchanged within these small run differences.
The dimensions are too small to support scaling claims.
Raw receipts are under `results/so5_*_baseline*.toml` and
`results/so5_*_idel_stack_200.toml`.

### Source and basis identity rerun

The initial comparison receipts did not record basis or loaded-method file
hashes. The focused rerun below used the same four-core, 16 GiB, 200-build
protocol. Each pinned run built and wrote a new segment basis; its candidate
read that exact file. The rerun receipts and serialized bases are saved as
`results/so5_*_provenance.toml` and `results/so5_n{6,7}_basis_provenance.bin`.

| N | Baseline basis-output SHA-256 = candidate basis-input SHA-256 | Build mean pinned → patch (ms) | Allocated pinned → patch (MB/build) | Peak RSS pinned → patch (GiB) | Matvec relative difference | Max energy difference |
|---:|---|---:|---:|---:|---:|---:|
| 6 | `0811e5f5d732d285aac4c8efc05a8b4b066eb6919401c120444be4ea177490d3` | 3.774 → 3.750 | 4.957 → 4.938 | 0.741 → 0.724 | 1.52e-16 | 0 |
| 7 | `03081998b9b760181e72a6c5d22e97f0ca40d898ec256bd74d52bea1e96f95d5` | 9.394 → 9.842 | 13.272 → 13.243 | 0.816 → 0.818 | 1.36e-16 | 1.60e-14 |

The loaded pinned `comp_operator.jl` SHA-256 in both baselines was
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`;
the patched file SHA-256 in both candidates was
`8b17d31ca0107664b1d6436320f3af78a0277002827e6d93947891611577c759`.
Composite `colptr`, `rowid`, and `idel` again matched exactly. Both candidate
runs passed the receipt's basis-hash, matvec, energy, and residual gates.
The second timing pair is mixed: N=6 changed little and N=7 ran slower.
These are process-level observations, not independent statistical repeats;
no reliable speedup or RSS reduction is established.

## Source-grounded bottleneck candidates

The remaining items are source-grounded hypotheses, not measured SO(5)
improvements.

1. `src/so3lver/core/seg_space.jl` uses full dense diagonalization with
   `eigen(Hermitian(Matrix(l2c2_mat)))` for each diagonal-QN sector when
   `nst_max` is zero, including `BuildSegSpaces`. Its eigenvector matrix and
   Casimir-filtered copies can produce large transient memory. Truncating
   states would change the Hilbert space and is not a safe default speed fix.
2. The implemented patch changes `idel[d] = hcat(idel[d], collect(ideli))`
   inside the connectivity loop to collecting columns and one final `stack`.
   The order and contents are identical in the tested SO(5) blocks. The
   measured gain is modest because there are only 152–191 connectivity pairs.
3. `src/so3lver/core/comp_operator.jl` allocates `zeros(T, cpspf.dim)` once per matvec worker and
   then reduces each worker's full output under a lock. This uses at least
   `8 * dimension * active_workers` bytes for Float64 partial outputs. For
   the archived N=22 Ising dimension 20,671,144 and 64 workers, this is
   approximately 9.86 GiB before other scratch and Krylov vectors. Reducing
   that memory would need a carefully validated write partition or reduction
   strategy because different work items can target the same output block.

The next memory/parallel work should group matvec contributions by a
disjoint destination `(sector, coupling channel)` range. A worker could then
own one output range and accumulate directly into the shared result, keeping
only its current Kronecker scratch. Work groups should be scheduled by the
existing cost estimate to retain load balance. This would remove the full
`dimension` partial vector per worker and the final full-vector locked
reductions. It needs regression checks for every destination range, signs,
energies, and residuals, plus a same-workload throughput/RSS comparison at
multiple thread counts. The later isolated implementation and its bounded
checks are documented in `SO5_CHANNEL_MATVEC.md`.

The archived N=18 and N=22 results are **Ising**, not SO(5). They establish
that segment and operator assembly have high transient RSS in this
implementation, but they do not quantify an SO(5) speedup. In the N=22
Ising receipt, segment construction reached 145.0 GiB high-water RSS while
ending at 12.6 GiB live RSS; Hamiltonian assembly reached 219.9 GiB
high-water RSS while ending at 82.3 GiB live RSS. The N=22 particle-hole
projector then OOM-killed the job, so there is no N=22 energy to compare.
