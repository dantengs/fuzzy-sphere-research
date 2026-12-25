# Output-channel-owned SO3lver matvec

`patches/comp_operator_channel_owned.patch` changes only
`src/so3lver/core/comp_operator.jl` in a copy of the pinned FuzzifiED 2.0.1
source. It preserves `*(cpop, std; num_th)` and the `CompOperator` layout.
The pinned archive and its extracted baseline source are unchanged. This
patch was tested **alone**, not combined with the separate `idel` build patch.

The pinned matvec creates a full `cpspf.dim` output vector for each worker,
then adds those vectors into the final output under a lock. The new matvec
builds a per-call CSR reverse index from the existing cost-sorted `wklist`
to destination sector `rowid[d][e]`. It schedules `(destination sector,
destination channel)` tasks dynamically. Each task owns the disjoint output
range `ptr_st[isec][ich]:ptr_st[isec][ich+1]-1`, visits incoming work in
the original relative cost order, and accumulates directly into that range.
Each worker keeps only its Kronecker-product scratch and small index buffers.
The reverse index is rebuilt per multiply, avoiding a serialized-struct or
public API change. Empty work returns one zeroed destination vector; the
worker count still clamps to at least one when `num_th <= 0`.

## Reproduce

Extract the pinned archive as described in `SO5_BENCHMARK.md`. Copy the
extracted `upstream/FuzzifiED.jl` directory to a separate package directory,
then apply `patches/comp_operator_channel_owned.patch` from that package's
root. Use its path for `--project` and its `src/FuzzifiED.jl` for
`SO3LVER_SOURCE`. Keep `SO3LVER_ROOT` pointing at the `Zhou_v0.0.1`
directory for archive verification. `scripts/benchmark_so5_dqcp.jl` checks
the SHA-256 of the file defining the loaded `BuildCompOperator` methods and
of the serialized basis input.
The loaded composite-operator file hashes were
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`
for pinned source and
`3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16`
for the channel-owned patch.

The recorded comparisons ran on cluster-example with Julia 1.11.7, one BLAS
thread, four allocated physical cores, 16 GiB job memory, and 200 matvec
repetitions after a warm call. The Julia process used one or four threads;
the benchmark set `FuzzifiED.NumThreads` accordingly. N=6 and N=7 both used
the `(s_i,s_j,2L)=(0,0,0)` block and the pinned serialized bases saved in
`results/so5_n6_basis_provenance.bin` and
`results/so5_n7_basis_provenance.bin`. Baseline receipts have suffix
`channel_base_t1/t4.toml`; patched receipts have
`channel_new_t1/t4.toml`.
With Python 3.11 or newer, run
`python scripts/verify_channel_matvec_results.py` from `Zhou_v0.0.1/`
to recheck receipt hashes and physics comparisons.

For each size and worker count, the patched receipt used the corresponding
pinned receipt as its reference. It checked the exact composite sector IDs,
channel pointers, `colptr`, `rowid`, and `idel`; all components of the
original random matvec; three additional deterministic vectors; two
eigenvalues; and residuals. A separate synthetic check in
`scripts/check_channel_matvec_edges.jl` exercised empty work, a 3×2
rectangular operator, ComplexF64, and `num_th=0/1/4` on both source trees.

| N | Workers | D | Matvec pinned → patch (ms) | Allocated pinned → patch (KiB/matvec) | Max probe relative difference | Max energy difference |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 123 | 0.934 → 0.862 | 359.7 → 292.3 | 0 | 0 |
| 6 | 4 | 123 | 0.651 → 0.613 | 367.3 → 296.9 | 1.83e-16 | 8.88e-15 |
| 7 | 1 | 586 | 2.398 → 2.259 | 891.3 → 721.5 | 0 | 0 |
| 7 | 4 | 586 | 1.815 → 1.764 | 912.7 → 729.9 | 3.43e-16 | 8.88e-15 |

Maximum absolute component differences across the three probes were at
most `7.11e-15`. All candidate residuals were below `1.8e-11`. The runs
allocated fewer bytes per matvec despite rebuilding the reverse index.
They are single-process measurements of very small blocks; they do not
establish a speedup at high core counts or large D.

The receipts also record `/proc/self/status` live RSS and process
high-water RSS after each stage. At N=6 and N=7 the patched four-thread
processes had **higher** post-matvec RSS than the pinned processes, while
the one-thread patched processes had lower RSS. Runtime compilation,
operator setup, and other allocations dominate these small-process totals.

| N | Workers | Post-matvec live RSS pinned → patch (MiB) | Process high-water RSS pinned → patch (MiB) |
|---:|---:|---:|---:|
| 6 | 1 | 585.6 → 570.9 | 584.5 → 568.3 |
| 6 | 4 | 696.3 → 724.3 | 694.4 → 729.9 |
| 7 | 1 | 596.7 → 582.5 | 595.8 → 582.4 |
| 7 | 4 | 703.9 → 722.7 | 700.9 → 726.7 |

The two RSS fields are sampled consecutively; a small intervening
allocation can make the later live sample exceed the earlier high-water
sample. Both are cumulative process observations, not matvec-only peaks.
The source change removes the specific `active_workers × cpspf.dim`
partial-output allocation, but the receipts do not demonstrate a lower
whole-process memory peak at these sizes. The scheduling cost and balance
at many output channels and high thread counts remain unmeasured.
For scale only, the archived **Ising** N=22 dimension 20,671,144 would
make 64 Float64 full-D worker outputs about 9.86 GiB; that figure is a
source-level allocation estimate, not an SO(5) benchmark result.

The next bounded measurement should use a larger existing SO(5) block only
after its expected dimension and operator memory are established, then
compare fixed workloads across thread counts on the same host. A cache for
the reverse index should be considered only if its per-call construction
shows up as a measured bottleneck; it would change the operator's stored
state and serialization assumptions.

A later, separate N=18 **Ising engine-level** memory check is documented in
`ISING_CHANNEL_N18.md`. Its measurements are not SO(5) DQCP results.
