# FuzzifiED vector-product optimization probes

The deployed FuzzifiED 1.3.0 JLL uses
`FuzzifiED_Fortran@19f21799fd34a2685ab766dd7af40babf1889f36`.
Its real sparse matrix-vector kernel allocates one dense output vector per
OpenMP worker, partitions columns statically, and serializes all complete-vector
reductions in an OpenMP `critical` region.

`fuzzified_vecprod_balanced.cpp` is an ABI-compatible, opt-in shim for that one
symbol.  It keeps all Julia/physics code and ARPACK safety buffers unchanged.
It provides five experimental kernels:

- `balanced-private`: the same asymptotic scratch size as the deployed kernel,
  nonzero-balanced column ranges, and output-row-parallel deterministic
  reduction.  Peak scratch does not increase.
- `atomic-split`: one shared forward output plus one column-owned reverse
  vector.  This replaces `threads * dim` scratch by `O(dim)` scratch, at the
  cost of atomic additions and non-deterministic floating-point addition order.
- `grouped-atomic`: one forward-scatter vector per small thread group plus one
  column-owned reverse vector.  With group size `g`, scratch is
  `O(ceil(threads/g) * dim + dim)`.  It trades more memory than `atomic-split`
  for less atomic contention, and is selected only by
  `FUZZIFIED_VEC_KERNEL=grouped-atomic`.  `FUZZIFIED_VEC_GROUP_SIZE` defaults
  to 8 and must be a positive integer.  Clean 48-core sweeps selected 16 at
  N=8 and 8 at N=9, so release runs should calibrate this value by matrix size
  and NUMA topology instead of hard-coding one global optimum.
- `grouped-reuse`: the same `O(ceil(threads/g) * dim + dim)` dense payload as
  `grouped-atomic`, held in one module-static aligned workspace and reused by
  later calls.  Group-local first touch reduces repeated allocation/page-fault
  work; real symmetric diagonal entries are routed once through the
  column-owned vector and avoid an atomic update.  A non-blocking atomic-flag
  RAII guard covers
  resize, zeroing, multiplication, and reduction.  A simultaneous or reentrant
  call that cannot acquire it runs the unchanged `grouped-atomic` path and
  never touches the reusable workspace.  This mode does **not** reduce the
  single-call peak below `grouped-atomic`: it trades persistent residency until
  DSO unload for lower warm-call overhead, and a concurrent fallback can add a
  second ordinary scratch allocation.  It caches no matrix pointer or sparse
  index.  Set `FUZZIFIED_VEC_VALIDATE_CSC=1` on validation runs to scan CSC
  pointer monotonicity and row bounds.
- `balanced-flat`: the private-scratch kernel with exact flattened-nonzero
  partitions that may split a long column.  It is a load-balance diagnostic.

The shim additionally exports the profiling-only
`fuzzified_vecprod_profile_hot_rows` entry point.  It performs one validated
CSC pass using the exact whole-column owner intervals of `grouped-reuse`,
counts updates and a writer-partition bit mask per destination row, and sums
`group_updates * (group_writers - 1)` only within threads that share the same
`group_forward` buffer.  The benchmark invokes it only when
`FUZZIFIED_VEC_HOT_ROW_PROFILE=1`; the projected
privatization cap and qualification threshold are set by
`FUZZIFIED_VEC_HOT_ROW_CAP_BYTES` (default 256 MiB) and
`FUZZIFIED_VEC_HOT_ROW_COVERAGE` (default 0.6).  This gate allocates metadata
only, changes no arithmetic, and does not enable hot-row privatization.
Before profiling, the benchmark warms the exact production `grouped-reuse`
entry point.  The profiler then requires the recorded actual OpenMP team to
match the requested team and fails closed on a mismatch.

The corrected real N=9/00m profile (job 1215, 48 physical cores, group 8)
covered only 26.1425% of the group-aware conflict score and 17.2609% of atomic
updates within the 240,206,792-byte projected scratch cap.  This is below the
60% qualification threshold, so hot-row privatization is a no-go.  The final
DSO passed the N=9 direct gate in job 1217 with relative L2 `2.279e-16` and
symmetry defect `2.879e-18`.

The `grouped-reuse` direct-matvec gate passed at N=8/N=9 on 48 physical cores:
relative L2 errors were `2.129e-16`/`2.300e-16`, and clean median speedups over
the original kernel were `1.448x`/`2.714x`.  Hot-kernel utilization reached
`83.25%`/`87.44%`.  Peak-memory results were mixed (N=8 `time` HWM +1.84%, N=9
-0.994%), so this is not a general peak-memory reduction.  See
`../O5_ROW_OWNER_SPMV_OPTIMIZATION_RESULTS_20260908.md` for immutable identities,
jobs, topology, and caveats.

The `grouped-reuse` path also passed a fresh full-eigensolve equivalence gate:
128 states were oversolved on each side, with complete prefixes of 96 states at
N=6 and 98 states at N=7 (96 cut a degenerate N=7 multiplet).  Maximum spectrum
differences were `3.331e-16`/`4.441e-16`, and maximum principal-angle sines were
`2.581e-8`/`4.470e-8`; all per-state H/L2/C2 residuals passed `1e-6`.  This is an
implementation-equivalence result, not physical acceptance.  The reports keep
`physical_accepted=false`.  Never replace the site JLL in place; point a fresh
immutable run snapshot at the shim and retain the original library as its
dependency/fallback.

On an EPYC 9755, the N=9 grouped-reuse kernel was fastest with 48 physical
cores packed close on one socket (`60.292 ms`).  One-socket spread, two-socket
close, and two-socket spread were respectively 36.39%, 73.72%, and 81.99%
slower even though STREAM bandwidth increased.  Until a qualified hot-row
prototype passes its own numerical and performance gates, production-style
runs should use one-socket close placement and socket-local first touch.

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
