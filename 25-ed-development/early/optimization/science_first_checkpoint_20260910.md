# SO(5) DQCP charged-F science-first checkpoint

State version: `dqcp-charged-ope-20260910-b`

## Objective

Obtain a physically valid, target-blind charged F shard at N=6, use it with
the registered zero-weight caches to compute external OPE observables, then
scale only after independent validation.

## Confirmed state

- Authoritative worktree inspected at `270683c`; charged campaign source is
  based on `e71d71b`.
- cluster-example has no charged F/G scientific shard.  The latest deployed
  `8c7a719` jobs failed before ED on a generator-manifest key mismatch.
- Remote runtime is Julia 1.11.7 with FuzzifiED 1.3.0; no charged worker is
  currently active.
- The `e71d71b` N=6 F manifest passes both Python deployment validation and
  the exact Julia manifest preflight when run from the LF-preserving archive.
- A real local N=6 F diagnostic run completed source and target eigensystems:
  24 and 36 states in 2275-dimensional sectors, with maximum Hamiltonian
  residuals `1.771349713998945e-14` and `4.482739466818173e-12`.
- The first run then exposed a two-versus-three argument `labels` bug.  With a
  minimal local diagnostic patch, the full shard completed and all payload
  SHA-256 values verified.
- The N=6 projection has two accepted near-zero K2 modes at all thresholds
  0.2, 0.25 and 0.3.  The old reported closure margin is
  `1.5487004083859688`; using only the physically eligible spin-1, C2=5
  targets gives a still-positive margin of about `0.49719`.
- Selected-state residuals are small, but the code did not yet enforce every
  L2/C2, normalization, finiteness and returned-count gate.

## Blocking corrections before promotion or remote launch

1. Fix `labels(nm, role, states)`.
2. Apply rectangular operators to kets before bra contraction.
3. Compute K2 closure from eligible spin-1, C2-matched targets only.
4. Remove the second application of negative `v0` in the downstream action
   factory and enforce affine-match residuals.
5. Enforce exact eigenpair count, finite normalized states, and H/L2/C2
   residual gates.

## Artifacts

- Diagnostic local manifest: `optimization/local_science_first_20260910_e71d71b_v1/n6_f_local_manifest.toml`
- Diagnostic shard: `optimization/local_science_first_20260910_e71d71b_v1/charged/n6_f_01_02`
- Patch receipt: `optimization/local_science_first_20260910_e71d71b_v1/LOCAL_PATCH_RECEIPT.md`
- Writable Git clone for authoritative fixes: `optimization/science_first_repo_20260910`

## Next action

Implement the five bounded corrections, independently review them, commit the
corrected source, rebuild an immutable local N=6 manifest, rerun the local
pilot, and only then deploy one unique N=6 F remote result root.

## Reviewed N=6 charged-F recovery

- Final reviewed commit: `b3071a1` (`Fix charged-sector physics gates and K2 reuse`).
- Independent physics verdict: PASS for the N=6 -> N=9 campaign scope.
- Final-source local N=6 F run: PASS in 26 s, basis dimensions 2275/2275,
  24 source and 36 target states.
- Maximum residuals: H `1.173e-14 / 2.980e-12`, L2
  `2.790e-11 / 3.869e-10`, C2 `5.886e-12 / 2.529e-10`
  (source / target).
- Eligible-target K2 closure margin remains `0.497192252`; signed projected
  modes are stable under the physics corrections.
- Payload SHA256SUMS verified 6/6 and `SHARD_READY` is present under
  `local_science_first_fixed_20260910_dirty_v2/charged/n6_f_01_02`.

## Immutable deployment bundle

- Bundle: `blind_vst_20260910/cluster_controls_b3071a1_science_v1`.
- Offline audit: PASS (60 archive members, 60/60 git blobs matched, eight
  N6--N9 manifests, six bundled generator pairs).
- `source.tar` SHA-256:
  `d6684ba0bfe23b065686b7216cf36cc513f1f885452a599f423940734c01128a`.
- Reserved remote control root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/vst_external_ope_science_20260910_b3071a1_v1`.
- Reserved remote result root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/vst_external_ope_science_20260910_b3071a1_v1`.
- Upload is pending explicit authorization to transfer the project source and
  control configuration to cluster-example; no scientific job has been submitted
  from this bundle yet.

## Deferred scope gate

- The N=10 cached adapter has the same historical double-application of
  negative `v0`; it must be corrected and independently reviewed before any
  N=10 extension. It does not affect the present N=6 -> N=9 release.
