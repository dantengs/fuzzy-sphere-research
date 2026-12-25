# FuzzifiED and ARPACK Safety

Read this reference when changing eigensolver wrappers, native buffer
lifetime, basis fingerprints, seed serialization, `ncv`, or package versions.
The workarounds here were validated for FuzzifiED 1.3.0 and must be re-audited
against another version's Julia wrapper and native ABI.

## Native eigenvector scratch column

FuzzifiED 1.3.0's Julia `GetEigensystem` wrapper can allocate an eigenvector
buffer with shape `dim x nev`, while the native real or complex `*neupd` path
may write `dim x (nev+1)`. The out-of-bounds column can corrupt Julia GC
metadata and cause a later crash, making an unrelated `GC.gc()` appear guilty.

The validated workaround:

1. allocate the native buffer as `dim x (nev+1)` for both real and complex
   entry points;
2. keep the matrix and all native-call arrays alive with `GC.@preserve` until
   the call returns;
3. preserve the package's argument types, `tol`, and native ABI;
4. return or copy only the first `nev` eigenvector columns;
5. force GC in a regression test after the solve.

Do not generalize this patch to a newer FuzzifiED release without inspecting
whether its wrapper already fixed the allocation.

## Enforce ARPACK dimensions together

For the nonsymmetric ARPACK path used by this wrapper, maintain

```text
nev + 2 <= ncv <= dim
```

for the actual requested `nev`, not only the CLI state count. Merely changing
`ncv` to `dim-1` is not sufficient and can leave `ncv-nev=1`. Validate user
input early, compute the effective `nev` for small sectors, and use a tested
dense or reduced-state fallback when a sector cannot satisfy the relation.

Keep `tol`, effective `ncv`, returned state count, Hamiltonian residuals, and
the final buffer shape in diagnostics. Test the boundary case where `ncv=dim`
as well as ordinary large sectors.

## Do not hash undefined basis bytes

Some configurations excluded from an `Ry` basis have `cfgr == -1`. The
corresponding `cffac` entries are not defined and may contain process-dependent
bytes. Hashing the whole `cffac` allocation therefore causes a valid
cross-process seed to be rejected even when the physical basis is identical.

Build a basis fingerprint from stable structural arrays and only defined
coefficients. For `cffac`, traverse active basis coordinates through
`grel[group,member]` and hash the coefficient attached to each valid member.
Continue to hash dimensions, sector labels, configuration maps, group
relations, source/Manifest identity, and the seed schema; do not weaken those
checks to make a seed load.

Verify the fingerprint in two independent processes and at different native
thread counts. The validated O(5) regression compared all executable
highest-weight sectors; sectors with dimension zero or one correctly have no
multi-state eigenseed.

## Seed coordinates and acceptance

Prefer canonical physical seed coordinates: one representative bit
configuration and physical amplitude per active symmetry group. Reconstruct
the current basis vector using the rebuilt, defined `cffac` value. Reject
duplicate or missing group coverage, nonfinite values, zero norm, identity
mismatch, or a Hamiltonian residual failure.

An exact ground vector can trap a multi-state Krylov solve in a one-dimensional
invariant subspace. Add a small deterministic orthogonal component and
renormalize; `1e-6` is a repository-tested starting value, not a universal
constant.

Write a new seed atomically only after all returned states and residuals pass.
Keep one previous generation. Never let two jobs write the same sector seed.

## Native object lifetime

`Confs`, `Basis`, `Operator`, and `OpMat` are backed by Julia arrays rather
than user-managed native handles in the audited path. Do not call speculative
`finalize!` functions or `empty!` arrays still referenced by another object.
Instead, keep owners in lexical scope through synchronous native calls, use
`GC.@preserve` where raw pointers cross the boundary, then drop all references
to a completed large matrix before constructing the next one.

## Minimum regression set

After changing any of these paths, run:

- the previously failing small sector with the extreme valid `ncv`;
- an ordinary real large-sector solve;
- a complex-entry-point smoke test;
- a forced GC immediately after diagonalization;
- cold versus warm results in two independent processes;
- basis fingerprints at one and several native threads;
- a low-N fixed-coupling spectrum comparison at the original tolerance;
- checkpoint, warm/resume, block/merge, and cross-N validation suites.

Compare identified low-energy data and invariant subspaces, not a fragile
last retained vector at a degeneracy boundary.
