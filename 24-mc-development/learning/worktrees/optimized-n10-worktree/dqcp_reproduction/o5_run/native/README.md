# FuzzifiED vector-product optimization probes

The deployed FuzzifiED 1.3.0 JLL uses
`FuzzifiED_Fortran@19f21799fd34a2685ab766dd7af40babf1889f36`.
Its real sparse matrix-vector kernel allocates one dense output vector per
OpenMP worker, partitions columns statically, and serializes all complete-vector
reductions in an OpenMP `critical` region.

`fuzzified_vecprod_balanced.cpp` is an ABI-compatible, opt-in shim for that one
symbol.  It keeps all Julia/physics code and ARPACK safety buffers unchanged.
It provides two experimental kernels:

- `balanced-private`: the same asymptotic scratch size as the deployed kernel,
  nonzero-balanced column ranges, and output-row-parallel deterministic
  reduction.  Peak scratch does not increase.
- `atomic-split`: one shared forward output plus one column-owned reverse
  vector.  This replaces `threads * dim` scratch by `O(dim)` scratch, at the
  cost of atomic additions and non-deterministic floating-point addition order.

Both are diagnostic until matvec, residual, complete-degenerate-subspace,
cache-identity, and cgroup-memory gates pass.  Never replace the site JLL in
place; point a fresh immutable run snapshot at the shim and retain the original
library as its dependency/fallback.

The same shim also exports an opt-in replacement for
`__bs_MOD_generate_bs_grel`.  It parallelizes the configuration-to-orbit fill
with atomic slot reservation, then sorts each (small) orbit to reproduce the
original ascending-configuration order exactly.  It reuses the caller's
`grel/grsz` storage and therefore adds no dimension-sized scratch allocation.

`__bs_MOD_generate_bs_cfgr` uses a deterministic three-stage construction:
parallel minimum-orbit representative discovery, a prefix over only the small
per-thread counts, and parallel disjoint-orbit fill.  It computes transformations
on demand instead of allocating the original `ncf*nqnz` transformation and
phase matrices.  Its only non-output storage that scales with the problem is an
`Int64` representative list of length `dim`; for the current `szz=2` sectors
this is smaller than the two eliminated transformation matrices.
