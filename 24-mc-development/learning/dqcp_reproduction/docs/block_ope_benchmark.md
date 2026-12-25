# SO(5) DQCP blocked OPE validation

The failed N=10 monolithic run had a weight-(1,1) basis dimension of
290,781,288 and counted 52,256,724,552 stored nonzero Hamiltonian elements.
With Float64 values and Int64 row indices, the sparse Hamiltonian alone would
require about 781 GiB.  The observed OOM point extrapolates to roughly
1.05--1.15 TiB including basis and eigensolver workspaces.

## Exact block decomposition

At half filling, Lz=0 and Cartan weight (1,1), the Hamiltonian preserves three
commuting Z2 symmetries:

- particle-hole P;
- exchange X of the two Cartan flavour pairs;
- rotation Ry(pi).

The other two individual Cartan flips do not preserve weight (1,1).  The
calculation therefore uses all eight `(P,X,Ry)` sectors.  The relevant target
states occur in the fixed sectors

- phi(5): `(-1,-1,+1)`;
- J(10): `(+1,+1,-1)`;
- T(14): `(+1,+1,+1)`.

The density components have exact Z2 characters
`n_L0 = (-1,-1,(-1)^L)`, which fixes every allowed source-to-target sector.

## Low-N validation

The strict comparison checks five scaling dimensions, four forward OPE
coefficients and four reverse-direction coefficients.  All checks use an
absolute and relative tolerance of `1e-8`.

| N | checks | maximum absolute difference | peak basis reduction | peak H nnz reduction |
|---:|---:|---:|---:|---:|
| 4 | 13/13 pass | 2.53e-14 | 6.19x | 9.24x |
| 6 | 13/13 pass | 3.73e-14 | 7.65x | 8.12x |
| 8 | 13/13 pass | 2.66e-14 | 7.96x | 8.01x |

For N=8, where sparse-matrix storage dominates over Julia startup overhead,
the measured peak RSS decreased from 6.659 GiB to 1020 MiB, a 6.69x
reduction.  The sum of separately launched blocked stages was 180.8 s versus
73.6 s for the monolithic process.  The parallel critical path estimated as
`zero + max(sector) + merge` is about 49.1 s, so the independent sector jobs
can reduce both memory and elapsed time when resources permit.

These measurements imply an N=10 eight-sector peak around 160--200 GiB for
the original eight-state target calculation.  Saving 50 low states and using
a Krylov dimension of 110 adds substantial vector storage; the production
sector request is therefore 260 GiB per independent task.

The blocked benchmark CSVs and text reports are stored under
`dqcp_analysis/results/so5_dqcp_ope_nm*_block8_*`.
