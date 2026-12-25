# Cache Identity, Recovery, and Publication

Read this reference when saving, loading, resuming, merging, migrating or
recovering numerical artifacts. Do not infer cache validity from a filename,
directory, file size, parseable serialization, or previous use.

Applies U2, U4 and U7.

## Keep restart objects distinct

| Object | Reuses | Does not prove |
|---|---|---|
| same-basis seed | initial physical vector | completed eigensystem or Krylov checkpoint |
| cross-N seed | symmetry-derived embedded vector | validity for another parity/model/representation |
| full eigencache | complete requested low-energy eigensystem | symmetry labels, cutoff stability or physical acceptance unless separately gated |
| phase checkpoint | completed internal phase with identity | completion of later phases |
| completion marker | validated payload/identity digest | authorship, physical interpretation, or future compatibility |
| DMRG checkpoint | MPS plus completed sweep state | ED-equivalent excited subspace |

Do not promote one tier by renaming or adding metadata.

## Canonical identity

Bind a full eigencache to:

- model scope, particle count/filling, exact couplings/tuning and scale inputs;
- complete sector labels, basis dimension and stable active-coordinate
  fingerprint;
- exact assembled H/component-term hash;
- requested, oversolved and published state counts;
- eigensolver tolerance, requested/effective ncv and relevant threads;
- runtime, package/ABI, lockfile and source hashes;
- state order, energy/label metadata and schema version;
- payload bytes, full SHA-256 and canonical identity digest.

Exact requested/effective counts are identity fields. A 96-state cache cannot
be sliced, renamed or silently treated as a 48-state cache. Derived views may
reference the original immutable cache with their own schema and provenance,
but they do not become another cache identity.

Hash only stable, defined basis coordinates. Native arrays may contain
undefined storage for inactive configurations; follow
[fuzzified-safety.md](fuzzified-safety.md).

## Seed protocol

Prefer canonical physical coordinates rather than raw process-dependent basis
columns. On load, rebuild the basis and require:

- schema/model/sector/basis/runtime identity;
- one-to-one coverage of active groups;
- finite nonzero norm and no duplicate coordinates;
- compatible source/Manifest hashes for production use.

For a multi-eigenstate Krylov solve, an exact ground-state seed may trap the
iteration in a one-dimensional invariant space. Add a small deterministic
component outside that direction and renormalize; any amplitude is a tested
configuration value, not a universal theorem.

Replace a seed atomically only after returned states and H residuals pass.
Keep a prior generation when recovery value justifies it. A legacy seed
missing provenance may be accepted only by an explicit migration path and
must not silently enter a production result.

## Write and read protocol

Writer:

1. acquire a lock scoped to the actual writer root;
2. fail if the final identity already exists unless exact reuse is verified;
3. write payload and receipt to a unique staging directory;
4. flush/close, compute bytes and full data hash;
5. independently recompute the canonical identity;
6. write a completion marker bound to payload and receipt hashes;
7. atomically publish the directory; never overwrite.

Reader:

1. reject symlinks/path escapes when the contract requires direct children;
2. validate schema and exact expected identity;
3. hash before load;
4. deserialize into a rebuilt canonical basis;
5. validate finite data, state count, ordering, norms, Gram and H residuals;
6. hash again after read;
7. run consumer-side label, cutoff and physical gates.

A header/identity digest check is not a full-data check. A completion SHA
detects corruption; it is not cryptographic authorship authentication.

## Quality tiers

```text
seed_hint
  < complete_eigencache
  < local_point_numerical_gate
  < cutoff_and_threshold_stability
  < physical_acceptance
```

Record each tier separately. A valid eigencache may deliberately leave L2/C2
label validity to a consumer-side gate, but the omission must be explicit.

## Shards and exact-set merge

Give every concurrent writer a disjoint result/cache root. If a package lock
covers an entire directory, one sector per directory is mandatory.

Validate every shard independently before merge. The merge must:

- require the exact expected set: no missing, duplicate, extra or mixed
  identities;
- recheck receipt, marker, full data SHA and canonical identity for each
  source;
- remain read-only with respect to validated sources;
- use hard links only on the same filesystem and verify their inode/link
  semantics when that is part of the design;
- stage the merged directory and publish by atomic rename;
- fail without publishing a partial official result.

Scheduler dependencies should target validated producers with `afterok`,
not merely compute exit. If a replacement shard gets a new job ID, rebuild
the dependency from the exact successful producer set.

## Recovery and migration

Build a content-bound recovery index of compatible successful shards. Reuse
unchanged data across batch versions; recompute only failed or incompatible
items. The recovery index itself needs schema, canonical paths, hashes and a
validator.

A compatibility adapter may add a missing field only when trusted provenance
determines it uniquely. It must preserve payload bytes and record the source
hash. It may not change generator coefficients, thresholds, state counts,
normalization or acceptance.

## Required tamper tests

- payload changed while marker is stale;
- marker/receipt changed while payload is intact;
- state-count or ncv rename/slice;
- path traversal, symlink, duplicate and unexpected shard;
- seed present without a completion marker;
- cache present with wrong model scope or actual-H hash;
- exact/near-degenerate publish boundary cut;
- interrupted staging directory;
- legacy schema passed without an explicit adapter.
