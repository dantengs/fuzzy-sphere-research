# Bounded composite-operator assembly experiment

`patches/comp_operator_assembly_num_th.patch` applies to the unchanged
FuzzifiED 2.0.1 archive (`f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`).
It replaces both unbounded `Threads.@threads :greedy` loops in
`BuildCompOperator` with at most `min(max(1, num_th), work_items)` spawned
tasks. An atomic counter distributes channels in the connectivity loop and
sector/channel pairs in the 9j loop. Each task writes disjoint array entries.
The existing `CompOperator` fields, connectivity order, 9j calculation, and
matvec are unchanged. The new `num_th` keyword defaults to
`FuzzifiED.NumThreads` and is forwarded by both overload families.
Empty work spawns zero tasks; nonpositive `num_th` uses one task when work
exists. A debug event reports the actual spawned task counts after assembly.

The standalone patched file has SHA-256
`b96da019431b1404904d88567ea4a455f49e676227da8e4feac066725f77959d`.
Applying the existing channel-owned matvec patch first and this assembly
patch second to a fresh pinned source gives SHA-256
`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`.
The pinned source hash is
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`.

## Small-block validation

cluster-example job 2832 ran on 16 allocated physical cores. The pinned N6
process used 16 Julia threads; standalone
and combined patched processes used 64 Julia threads but requested only
assembly caps 1, 4, and 16. No 64-worker assembly or N22 run was made.
All N6 processes loaded the identical serialized SO(5) segment basis
(`f5bf411743d3dff133f72553be08b6baf00f32c3887eae234012e3243d602080`)
and used the same normalized probe vector. The Hamiltonian was the pinned
N6 `(sA,sB,2L)=(0,0,0)` DQCP block. The harness discarded one matching
`@timed` build before each measured build to exclude first-call compilation.

| Requested `num_th` | Connectivity tasks | 9j tasks | Standalone allocation (MiB) | Combined allocation (MiB) |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 4.724 | 4.730 |
| 4 | 4 | 4 | 4.733 | 4.726 |
| 16 | 12 | 16 | 4.740 | 4.738 |

The pinned 16-Julia-thread build allocated 4.761 MiB. The patched receipts
also record live RSS before/after and cumulative process HWM. These process
figures cannot be compared as isolated assembly peaks across different
Julia thread counts or build order. The allocation samples support the
bounded patch's small-block overhead only; they do not establish an N22
memory benefit.

`scripts/verify_comp_operator_assembly_cap.py` checks exact `colptr`,
`rowid`, `idel`, every 9j matrix shape/value, and `wklist` against pinned
source for each cap. For the combined patch, maximum N6 matvec component
difference was `8.88e-16`, relative difference `1.23e-16`, energy difference
`1.60e-14`, and relative residual `5.25e-12`. `num_th=0` produced task
counts `[1,1]`; empty `cpd` produced `[0,0]` and a zero output. The
no-prebuilt-`sgop` overload forwarded `num_th=4` as `[4,4]` and clamps
`num_th=0` to one before calling `BuildSegOperators`. Its zero-worker and
one-worker connectivity and 9j arrays matched exactly, with matvec and
energy differences below the regression tolerances.

Job 2832 additionally compared a **rectangular ComplexF64** identity
operator, input dimension 123 and output dimension 4. It spawned `[1,4]`
tasks for `num_th=4`; connectivity, 9j values, and complex output matched
pinned source exactly. All relevant receipts are in `results/assemblycap_n6_*_final.toml`
and `results/assemblycap_n6_edge_*.toml`. Recheck with:

```text
python scripts/verify_comp_operator_assembly_cap.py \
  results/assemblycap_n6_pinned_final.toml \
  results/assemblycap_n6_bounded_final.toml \
  results/so5_n6_basis.bin \
  results/assemblycap_n6_combined_final.toml \
  results/assemblycap_n6_edge_pinned.toml \
  results/assemblycap_n6_edge_combined.toml
```

This patch caps the composite assembly tasks. It does not change
`BuildSegSpace`, its native sparse/dense operations, BLAS, or the running
N22 job. The N22 Stage1 OOM remains a separate, unresolved memory issue.
