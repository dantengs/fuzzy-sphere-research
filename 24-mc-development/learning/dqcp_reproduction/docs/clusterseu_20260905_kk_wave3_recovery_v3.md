# N=10 wave-3 recovery v3

## Bounded root cause

Job 104 did not expose a cache hash or compact/full pairing failure.  It hit a
later invariant added by the cached projected-OPE adapter:

```julia
issorted(level.energy for level in levels)
```

That is not part of the cache producer's contract.  In
`so5_dqcp_ope_block.jl`, `diagonalize_block` stores the arrays returned by
`GetEigensystem` directly and assigns `index=i`; the persisted `state_index`
and `operator_id` therefore encode solver-return identity, not global energy
rank.  The authoritative 2026-09-04 validator requires the persisted records
to be exactly `state_index == 1:50`, checks each operator ID, and compares every
compact candidate to `states.levels[candidate.state_index]`; it does not demand
monotone energies.  Energy ordering is imposed downstream only where needed:
`pick` sorts its filtered candidates, and the scalar K-dagger-K analysis sorts
the filtered scalar and vector subspaces.

The v3 adapter consequently preserves `state_index` and operator identity and
does not permute a full cache.  It replaces only the invalid global-order gate
with the stricter storage-order condition
`[level.state_index for level in levels] == 1:length(levels)`.  All existing
hash, schema, role, Hamiltonian, sector, operator-ID, compact/full state,
residual, finiteness, vector-dimension, and normalization gates remain active.

## New diagnostic and immutable root

The new result root is exactly:

`clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3`

The worker writes `cache_energy_order_diagnostics.csv` with exactly eleven
rows (zero sectors 1, 2, 13 and weight-(1,1) sectors 1 through 8).  It reports
the adjacent inversion count, largest downward step and its two state indices,
maximum displacement between storage and stable energy rank, and energy range.
The validator checks coverage and internal consistency.  The diagnostic is
hashed in `recovery_provenance.csv` and in the final publication manifest.

This diagnostic does not introduce a numerical rejection threshold for an
inversion: such a threshold would silently restore the unsupported global
ordering assumption.  Corruption remains fail-closed through exact storage
index, operator identity, compact/full labels and vectors, and numerical gates.

## Deployment and controlled submission

These commands are documentation only; no local development command connects
to ResearchCluster or submits a job.

```bash
project=/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/project
config="$project/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv"
deployment="$project/docs/clusterseu_20260905_kk_wave3_recovery_v3_deployment.sha256"

"$project/dqcp_analysis/clusterseu_20260905_make_kk_recovery_manifest_v3.sh" \
  "$config" "$deployment"
deployment_sha=$(sha256sum -- "$deployment" | awk '{print $1}')

# First exercise Slurm admission without submission.
"$project/dqcp_analysis/clusterseu_20260905_submit_kk_recovery_v3.sh" \
  --mode=test-only --deployment-manifest="$deployment" \
  --deployment-sha256="$deployment_sha" --cache-config="$config" \
  --zero1-manifest-sha256="$ZERO1_MANIFEST_SHA256" \
  --zero2-manifest-sha256="$ZERO2_MANIFEST_SHA256" \
  --zero13-manifest-sha256="$ZERO13_MANIFEST_SHA256"

# Submission remains a separate, explicit action.
"$project/dqcp_analysis/clusterseu_20260905_submit_kk_recovery_v3.sh" \
  --mode=submit --deployment-manifest="$deployment" \
  --deployment-sha256="$deployment_sha" --cache-config="$config" \
  --zero1-manifest-sha256="$ZERO1_MANIFEST_SHA256" \
  --zero2-manifest-sha256="$ZERO2_MANIFEST_SHA256" \
  --zero13-manifest-sha256="$ZERO13_MANIFEST_SHA256" \
  --approval-ack=clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v3
```

The submitter schedules one 256-core, 320-GiB job, excludes
`example-node-384-4`, gates the successful zero-cache jobs 94/96/97 and their
manifest hashes, binds the canonical eight-row weight-cache config through the
deployment manifest, and refuses an existing v3 root or receipt.  It neither
recomputes nor modifies jobs 93/94/96/97 or the failed v2 root.

## Submission checkpoint

- Deployment manifest SHA-256: `bfa45f0b9977d5877702ae5cb8c37572c648c07e5f6005a056ec79373c71e19b`
- Slurm `--test-only`: passed after all 20 manifest entries and the three zero-cache gates were verified.
- Submitted job: `120`
- Initial state: `PENDING (Resources)` because all non-reserved AMD nodes were occupied.
- Submission receipt: `/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_prod_20260905_kk_n10_wave3_recovery_v3_submission.tsv`
- Monitoring automation: `n10-kk-v3-120`; it is read-only and never retries, cancels, or modifies data.

The user-authorized retry therefore reuses every validated input and creates
only the unique v3 result root.  No cache, v1/v2 result, permission, or cluster
configuration was changed.
