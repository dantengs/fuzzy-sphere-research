# GPU development migration package

This package preserves the fuzzy-sphere GPU repository state as of
2026-09-14 without rewriting the active working tree.

- `branches/fuzzy-sphere-gpu-branches-20260914.bundle` contains all four GPU
  branch refs and their complete committed history.
- `wip/exact-l-julia111-working-tree.patch` contains tracked changes relative
  to `9c94a8a`.
- `wip/untracked-files/` is a path-preserving snapshot of the 462 untracked
  source, test, documentation, and Julia 1.11 environment files present before
  this migration package was created.
- `manifests/gpu-migration-files.csv` records relative path, byte length, and
  SHA-256 for package files.

The canonical GPU result artifacts remain under the repository-level
`results/` directory; they were already inside the requested destination and
were not duplicated here. Legacy O(5) branch and artifact material is stored
separately under `../o5_legacy_20260914/` and imported into Git under the
`archive/o5/*` namespace.

See `../../FUZZY_SPHERE_GPU_BRANCH_OPTIMIZATION_AND_MIGRATION_20260914.md` for
the branch-by-branch optimization audit, result boundaries, and migration
verification hashes.
