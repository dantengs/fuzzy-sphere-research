# N=10 wave-3 recovery v2 state delta

State version: `clusterseu-dqcp-kk-batch-wave3-recovery-v2-ready`

This recovery reruns only the failed N=10 cache-aware wave-3 job.  Successful
jobs 93, 94, 96 and 97 and the failed job-98 root are read-only inputs/history;
none is resubmitted, copied or overwritten.  The only permitted new result
root is:

`clusterseu_prod_20260905_kk_n10_cached_projected_ope_v2`

## Failure and memory diagnosis

Job 98 failed because a GNU text-mode sha256sum line has two separator spaces.
The v1 generic `split(...; limit=2)` retained the second space at the start of
the filename and attempted to open ` validation_step.id`.  V2 parses raw bytes
and accepts the canonical zero-job manifest only as 64 lowercase hex digits,
two ASCII spaces, an approved portable basename and LF.  It additionally
requires the exact ordered eight-file zero-job manifest.  One/three spaces,
binary markers, tabs, CRLF, NUL, escape prefixes, absolute/nested/traversal
paths, duplicate, extra, reordered and unterminated rows fail closed.

The 119,298,052 KiB peak is not evidence that Julia loaded a cache inside its
SHA helper: v1 used `SHA.sha256(io)`, whose Julia 1.10 implementation is already
buffered.  The peak is close to eight 14.5 GiB full caches read sequentially,
so the best-supported inference is file/page-cache accounting by Slurm/cgroup,
possibly combined with delayed reclaim.  V2 nevertheless makes the heap bound
auditable with `SHA2_256_CTX`, one fixed 64 KiB buffer and `readbytes!`.  Each
large input is hashed once before deserialization.  The final validator checks
the resolved hashes and cheap file identity without rereading approximately
116 GiB a second time.

Between the initial hash and later deserialization, v2 requires unchanged file
size and mtime before every payload open.  The remaining sub-stat race is
controlled operationally by using only the completed SUCCESS+VALIDATED roots,
an empty queue and exact predecessor job/root/manifest-digest allowlists.

The cache configuration itself is also an exact allowlisted input.  Its only
accepted path is
`project/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv`.
The submitter, worker and validator independently require that path, compute
its SHA-256, and require an exactly matching entry for that relative pathname
in the anchored deployment manifest.  `launch.meta` and
`recovery_provenance.csv` both record the path and digest.  A different file
is rejected even if it also contains eight syntactically valid rows.

## New files

Under `dqcp_reproduction/dqcp_analysis`:

- `dqcp_kk_recovery_contract_20260905_v2.jl`
- `dqcp_cached_projected_ope_20260905_v2.jl`
- `dqcp_kk_validate_20260905_v2.jl`
- `clusterseu_20260905_kk_common_v2.sh`
- `clusterseu_20260905_kk_wave3_n10_v2.slurm.sh`
- `clusterseu_20260905_make_kk_recovery_manifest_v2.sh`
- `clusterseu_20260905_submit_kk_recovery_v2.sh`
- `test_dqcp_kk_recovery_20260905_v2.jl`
- `test_dqcp_cached_payload_recovery_20260905_v2.jl`

The present document is the only new recovery file under `docs`.  Existing
production files, failed output, project environments and cache files were not
modified.

## Local validation

- `Meta.parseall`: 5/5 new Julia files passed.
- Parser, explicit streaming SHA, cache-config binding and scheduler suite:
  52/52 passed.  This includes rejection of an alternative eight-row config
  and of a canonical-path config changed after the deployment digest.
- Hash-bound payload and size/mtime mutation suite: 5/5 passed under the DQCP
  project with `--compiled-modules=no`.
- Recovery adapter and validator project loads: 2/2 passed.
- Bash syntax: 4/4 recovery scripts passed.
- Existing synthetic publication suite against the v2 common runtime: 4/4
  passed, including hash failure and marker-publication failure paths.

No ResearchCluster command, scheduler submission or N=10 cache load was performed
locally.

## Independently controlled deployment and test-only commands

On ResearchCluster, after copying only the new recovery files, first record the
three already-successful zero-job manifest digests:

```bash
job_root=/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
cache_config="$project_dir/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv"
deployment="$project_dir/docs/clusterseu_20260905_kk_wave3_recovery_v2_deployment.sha256"
z1_sha=$(sha256sum -- "$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s01/sha256.txt" | awk '{print $1}')
z2_sha=$(sha256sum -- "$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s02/sha256.txt" | awk '{print $1}')
z13_sha=$(sha256sum -- "$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s13/sha256.txt" | awk '{print $1}')
bash dqcp_analysis/clusterseu_20260905_make_kk_recovery_manifest_v2.sh "$cache_config" "$deployment"
deployment_sha=$(sha256sum -- "$deployment" | awk '{print $1}')
bash dqcp_analysis/clusterseu_20260905_submit_kk_recovery_v2.sh \
  --mode=test-only \
  --deployment-manifest="$deployment" \
  --deployment-sha256="$deployment_sha" \
  --cache-config="$cache_config" \
  --zero1-manifest-sha256="$z1_sha" \
  --zero2-manifest-sha256="$z2_sha" \
  --zero13-manifest-sha256="$z13_sha"
```

Only after independent review and a successful `sbatch --test-only`, the
separately controlled one-job submission uses the same arguments plus:

```bash
  --mode=submit \
  --approval-ack=clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v2
```

The submitter reserves the unique recovery receipt before `sbatch` and refuses
an existing receipt or v2 result root.  An ambiguous scheduler response must be
inspected manually and must not be retried through the submitter.
