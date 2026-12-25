# Four-tower compact C/D8 status

`FourTowerCD8.jl` is a separate reduced-basis layer; it does not modify
`FourTowerDQCP.jl`.  Each `C=P*Ry`, `X1`, `X2`, or `X` input `FourChannel`
has one output channel.  The only non-permutation part is a cached, dense
one-tower alpha block.  For a cluster exchange, the source alpha factors must
be routed explicitly in the native `alpha4`-fast layout; a plain Kronecker
product is wrong once the N=8 tower multiplicities occur.

Validated results:

| size | exact-L dimension | C+, W+++ | principal hard gates |
|---|---:|---:|---|
| N=4 | 26 | 9 | generator/global-Fock `2.57e-15`; group `1.24e-14`; H commutator `2.26e-15` |
| N=6 | 556 | 75 | generator/global-Fock `3.84e-14`; group `1.31e-13`; H commutator `3.77e-15` |
| N=8 | 26,452 | 1,995 | channel/action group `7.37e-15`; packed-H commutator `7.74e-15`; projector idempotency `2.21e-15` |
| N=9 | 213,944 | 14,238 | character-rank target agrees with the independent signed-Fock census |

The N=4 and N=6 checks compare each reduced generator to the signed
global-Fock action projected through `Utree`; they do not merely compare
characters.  The N=8 test exercises the first alpha-bearing channels without
building a global Utree.  A separate packed-H probe used `1,065,372,272` B
and produced the N=8 commutator above.

N=9 channel-only compact preflight used one Julia thread.  Timings were
`0.0299238 s` to enumerate channels, `59.7103671 s` to construct the four
generator actions, and `0.0635895 s` for one C+ W+++ projector apply.
`summarysize((sector,actions,projector)) = 61,473,240` B and Julia
`Sys.maxrss() = 588,222,464` B.  It builds no Hamiltonian, packed CSC, dense
matrix, global m-scheme matrix, or Utree.  The peak is process-level RSS, so
cluster comparisons should also retain scheduler peak-RSS accounting.

This resolves compact discrete C/D8 projection only.  It does not resolve
`C2_Sp`/SO(5) copies or introduce rectangular source-target operators.

## Orbit isometry and N=9 compact BlockLazy run

`OrbitIsometry` decomposes the full reduced basis into finite `C x D8`
channel orbits and diagonalizes the target projector only within each orbit.
`lift` and `restrict` are adjoints; `CompactOperator` wraps a full reduced
operator as `restrict * H * lift`.  This retains a small dense coefficient
block only where the one-tower alpha gauge requires it, and never materializes
a global `213944 x 14238` isometry.

The N=9 production-shaped run used `build_block_lazy_sector(9)` and one
`BlockLazyOperator(:H)` construction.  It obtained compact dimension 14,238,
finite output, lift norm residual `2.22e-16`, and H leakage
`4.38e-15`.  Timings (one Julia thread) were block build `64.256 s`, C/D8
actions `56.498 s`, orbit isometry `2.397 s`, first/steady compact matvec
`0.946/0.950 s`.  The compact wrapper allocation is not yet preallocated:
the 120-step fully reorthogonalized Lanczos took `112.571 s`.

The resulting first four eigenvalues of `H=Hden-0.915 Hpair` are
`12.48294773182338`, `14.903393854580436`, `17.220290692214462`, and
`18.754347198546654`, with normalized residuals below `6.34e-15`.
The measured combined `summarysize` was `755,186,056` B and `Sys.maxrss()`
was `3,285,565,440` B.

## Independent N=9 invariance gate

`test_n9_compact_invariance.jl` independently rebuilt BlockLazy, C/D8 actions,
and the orbit isometry once, then tested three deterministic compact probes at
seeds `0.071`, `0.137`, and `0.223`; every reported residual is required to
be at most `1e-12`.

| seed | projector membership | generator membership | restrict(lift(x)) | lift norm | Hden leakage | Hpair leakage |
|---:|---:|---:|---:|---:|---:|---:|
| 0.071 | 8.886e-15 | 4.601e-15 | 3.237e-15 | 6.661e-16 | 4.073e-15 | 5.577e-15 |
| 0.137 | 8.918e-15 | 4.617e-15 | 3.744e-15 | 6.661e-16 | 4.566e-15 | 6.408e-15 |
| 0.223 | 8.750e-15 | 4.544e-15 | 3.111e-15 | 2.220e-16 | 3.914e-15 | 5.530e-15 |

That gate took block/actions/isometry `67.299/59.052/2.649 s`, with one
thread, combined `summarysize=712,920,088` B, and
`Sys.maxrss()=2,587,050,000` B.  Its FNV-1a-64 source hashes were
`FourTowerCD8.jl=88a5306399f9b680` and
`FourTowerDQCP.jl=ef60e3d3d5ffd1c9`.
