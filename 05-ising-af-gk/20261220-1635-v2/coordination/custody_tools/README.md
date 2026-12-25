# Opaque per-role capture lock

`capture_lock.py` is a separate custody tool, not part of the already frozen scientific bundle. It never reads keys, decrypts artifacts, imports role code, interprets numerical results, changes existing run files, submits jobs or cancels jobs. Copying is byte-for-byte and includes every regular file in the selected role's trees, including unexpected suffixes, nested attempts and private startup streams.

Run only after independent infrastructure review, using the existing runtime:

```text
/nfs/work/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s capture_lock.py --run /nfs/work/researcher/ising_af_gk_20261220_run_v1 --role ed --job 32017 --lockdir NEW_ABSOLUTE_ROLE_LOCK_DIRECTORY
```

The lock parent must already exist. An existing lock directory is always refused. All path components must be free of symlinks and `..`; the lock must be outside and separate from the run. The CLI emits only role/job, lock/archive digests, a lock path and a file count; on failure it emits only a fixed failure status with the role/job/lock path. It never prints scheduler output or captured file contents.

## Terminal gate and capture scope

Before creating the lock directory, the tool calls `scontrol show job --oneliner JOB`. It requires exactly that ordinary job ID, an allowlisted terminal state, and exact `Command`, `StdOut` and `StdErr` paths for the selected run and role. RUNNING, PENDING and other nonterminal/unknown states are refused. Terminal failures are preserved as failures and are not discarded. The exact initial scheduler record is archived, and a second terminal record is saved and hash-bound after copying.

### Explicit archived-scheduler mode for purged records

Live mode remains the default and never automatically falls back. If Slurm has purged a job, an independently registered saved terminal record may be supplied explicitly:

```text
... capture_lock_v2.py --run RUN --role ed --job JOB --lockdir NEW_LOCK --scheduler-record REGISTERED_RECORD_COPY --scheduler-sha256 REGISTERED_SHA256 --scheduler-origin ORIGINAL_COORDINATOR_RECORD_IDENTIFIER
```

Both record path and exact lowercase SHA256 are required together. The registered copy must be independently stored outside the run and lock directories and must not be a symlink. The tool checks those exact bytes on both reads and applies the same explicit job/state/script/stdout/stderr binding checks as live mode. It makes no Slurm query in archived mode. Supplying a correct hash for a RUNNING/PENDING record still fails. No completion is inferred from the existence of outputs, an exit-code-looking filename, or the absence of a job from the queue.

The record path and hash must come from independent coordinator registration, not from a hash invented after inspecting scientific output. `--scheduler-origin` optionally preserves the original local registration identifier when a verified copy is uploaded. This is an archived terminal observation, not a claim that current Slurm state was queried or that a later restart is impossible. Consumers must reconcile the registered original record, submission/no-requeue provenance and the new lock explicitly. Existing remote tool versions and failed capture attempts must be retained; use a new uploaded version filename and a new lock path for this retry.

Scope relative to RUN:

- `bundle.json`, `PREPARED.json`, `deployment.sha256`, the complete `evidence/` tree.
- `manifests/ROLE.json`, `scripts/ROLE.sbatch`, complete `sources/ROLE/`.
- Complete `receipts/ROLE/`, `private/ROLE/` and `attempts/ROLE/` trees.

All regular files and empty directories under those trees are captured, including unexpected files and nested retry/attempt directories. No extension filter is applied. Missing output trees or receipts are recorded, which permits custody of startup failures. Sources/provenance must exist. Keys, the other role and unrelated run-root entries are outside scope and are not read; this is essential while the other role is still running. An attempt outside the manifest's registered `attempts/ROLE` tree needs its own explicit capture and is not silently inferred to belong to this job.

File identities, sizes and modification/change times are checked around copying; source hashes are recomputed, the complete tree is rechecked after the final scheduler observation, and the archived manifest digest must equal the parsed manifest's digest. Unsupported entries, symlinks or changes cause an incomplete lock rather than an apparently completed one. All originals are preserved.

## Wire format: `opaque-role-lock/1`

The atomic commit marker is `LOCK.json`. Before its durable publication the directory contains `INCOMPLETE.json`; a caught failure also adds `FAILED.json` with a generic stage and exception type only. Partial files are preserved. A valid `LOCK.json` is authoritative even if a crash leaves a redundant `INCOMPLETE.json` or `LOCK.pending` after commit; consumers must still verify every digest before accepting it.

`LOCK.json` fields:

- `schema`, `role`, `job`, `run`.
- `scheduler`: `{job, state, exit_code}`; `scheduler_initial_sha256`, `scheduler_final_sha256`.
- Additive v2 fields: `capture_revision: "capture-lock/2"`, `scheduler_observation_mode: "live" | "archived"`, `scheduler_record_source: null | {registered_path, registered_sha256, origin, scope}`. The record source's scope explicitly limits archived mode to its registered historical observation.
- `manifest_sha256`: hash of the exact archived role manifest; `image`: the manifest's frozen bundle identity, copied without alteration.
- `archive`: `capture.tar`; `archive_sha256`; `inventory_sha256`.
- `receipt_sha256`: digest of the exact `receipts/ROLE/receipt.boxlines`, or null if absent.
- `source_inventory_matches_manifest`: exact relative source-file inventory comparison, false for unexpected source subdirectories. Extra source bytes are still archived.
- `provenance_sha256`: byte digests for `bundle.json`, `PREPARED.json`, `deployment.sha256`.
- `files`, `completed_unix`, and a textual `eligibility` boundary: this is custody only, not scientific eligibility or success.

The digest of `LOCK.json` itself is returned by the CLI and should be recorded in the coordinator's write-once registration. `inventory.json` has schema `opaque-role-inventory/1`, explicit `scope`, `missing`, `entries`, and scope-policy text. Each entry is keyed by its exact RUN-relative POSIX path, with `{kind: "file", size, sha256}` or `{kind: "directory"}`.

The schema name and existing archive mapping remain `opaque-role-lock/1`; v2 adds provenance fields without changing existing fields or member paths. An older lock lacking the additive fields was live-only. An audit reader must explicitly recognize archived mode instead of silently treating its second identical saved record as a fresh live observation. In archived mode both scheduler digests bind the exact registered bytes; `scheduler-initial.txt` and `scheduler-final.txt` preserve that source record unchanged.

## Archive mapping for independent audit

`capture.tar` has only regular-file and directory members:

- `scheduler-initial.txt`: exact initial `scontrol` stdout.
- `run/PATH`: each selected RUN-relative path. Examples: `run/manifests/ed.json`, `run/receipts/ed/receipt.boxlines`, `run/attempts/ed/spectra.box`, `run/private/ed/32017.stderr`.

`scheduler-final.txt` is stored beside the archive and covered by `scheduler_final_sha256`. It is not inside the archive. Audit must verify the coordinator-registered LOCK digest, archive/inventory/scheduler digests, every member digest and exact member set, role/job/path bindings, source manifest identity and expected frozen bundle before any authorized artifact decryption. It must preserve terminal failures and unexpected files. The capture tool has no audit or release capability.

Archive and metadata files are mode 0400 under a mode-0700 lock directory. This is read-only, hash-bound procedural custody under the same account, not owner-proof filesystem immutability or a separate-account security boundary.

## Pure synthetic tests

`test_capture_lock.py` uses fake scheduler records and opaque dummy bytes only. It never contacts the cluster or imports science. It checks terminal gating, complete archive bytes and unexpected files, no key/other-role access, overwrite refusal, symlink/path refusal, partial-lock records, source nesting, mutation detection and terminal-failure preservation.
