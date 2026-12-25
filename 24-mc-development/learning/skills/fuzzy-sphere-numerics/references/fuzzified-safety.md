# FuzzifiED and ARPACK Safety

Read this reference when changing FuzzifiED eigensolver wrappers, native
buffer lifetimes, `ncv`, basis fingerprints, seed serialization, or package
versions. Do not apply the version-specific workaround to a new release
without inspecting its Julia wrapper and native ABI.

Applies U2 and U3.

## FuzzifiED 1.3 native eigenvector buffer

In the audited FuzzifiED 1.3.0 path, the Julia wrapper may allocate an
eigenvector buffer with shape `dim x nev` while native `*neupd` writes a
scratch column `nev+1`. This can corrupt GC metadata and make a later
`GC.gc()` appear responsible.

The validated workaround:

1. allocate `dim x (nev+1)` for real and complex entry points;
2. preserve every array whose pointer crosses the ABI with `GC.@preserve`;
3. retain exact argument types, tolerance and calling convention;
4. expose/copy only the first `nev` columns;
5. force GC immediately after a regression solve.

Re-audit this behavior after any FuzzifiED/FuzzifiED_jll/runtime change. If
the upstream wrapper is fixed, do not retain an unnecessary fork by habit.

## Enforce ARPACK dimensions together

For the audited nonsymmetric ARPACK route, require

```text
nev + 2 <= ncv <= dim
```

using the effective `nev` in the actual sector. Reducing `ncv` alone can
leave an invalid one-column gap. Validate CLI input early, record requested
and effective values, and use a tested dense/reduced-state fallback for tiny
sectors that cannot satisfy the relation.

Test ordinary large sectors, the smallest valid sector, `ncv=dim`, real and
complex entry points, and forced GC.

## Fingerprint only defined coordinates

Some configurations outside a discrete-symmetry basis have inactive group
indices; associated coefficient storage can contain undefined,
process-dependent bytes. Do not hash the full backing allocation.

Build fingerprints from:

- model/sector labels and dimensions;
- stable configuration and group-relation arrays;
- only active basis coordinates and their defined coefficients;
- source/runtime/Manifest identity and cache schema.

Verify the fingerprint in independent processes and at multiple native thread
counts. A stable fingerprint must not be achieved by dropping sector, source
or dimension checks.

## Seed reconstruction

Store canonical physical coordinates when possible: one representative
configuration and physical amplitude per active symmetry group. Reconstruct
the current basis vector with the rebuilt, defined group coefficient.

Reject missing/duplicate groups, nonfinite values, zero norm, model/basis
identity mismatch, and incompatible provenance. Add a deterministic
out-of-eigenvector component for a multi-state solve and renormalize.

## Native object lifetime

`Confs`, `Basis`, `Operator` and `OpMat` may be backed by Julia arrays.
Do not call speculative native finalizers or empty arrays still referenced by
another object. Keep owners in lexical scope through synchronous native calls,
use `GC.@preserve` at raw-pointer boundaries, then drop all references to a
completed large matrix before constructing the next one.

Pass concrete contiguous vectors to native-backed matvecs unless the audited
version has a view-safe method.

## Minimum regression set

- previously failing extreme valid `ncv` sector;
- ordinary real and complex solves;
- forced GC immediately after diagonalization;
- cold/seeded results in independent processes;
- active-coordinate fingerprints across process/thread changes;
- exact-degeneracy refinement and projectors;
- low-N spectrum at the original tolerance;
- checkpoint/eigencache/shard/merge recovery;
- package-version upgrade with ABI inspection.

Compare low-energy invariants and subspaces, not the last arbitrary vector at
a degeneracy boundary.
