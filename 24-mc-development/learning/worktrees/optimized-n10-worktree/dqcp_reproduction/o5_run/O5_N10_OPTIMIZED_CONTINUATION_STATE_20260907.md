# O(5) N=10 optimized-continuation checkpoint (2026-09-07)

## Release basis

- Integration branch: `codex/o5-n10-optimized-continuation`
- Optimization parent: `f4f7e009` (`d266b1d` contains the validated CPU/memory work)
- Production-wave parent: `66be72f61ea18f`
- Julia contract: exactly `1.11.7`
- Existing sector results are immutable inputs; the continuation must not resubmit a cold sector solve.

## Live wave at the implementation checkpoint

- Coarse jobs: `995..1001`; only `996` remained active at the last live audit.
- Fine jobs: `1002..1008`; `1002..1005` remained active and `1006..1008` remained pending at the last live audit.
- Completed sectors are accepted only through their release-bound completion marker, launch metadata, runtime identity, full cache hash, and residual/state-vector gates.

## Continuation DAG and release gates

1. Validate the immutable current-wave operations manifest, authorization marker, `jobs.tsv`, all effective scheduler snapshots, all effective release gates, and every entry in `pre_release.sha256` by rehashing its referenced file.
2. After all seven cohort artifacts pass, merge by hard-linking the already computed caches into a new, uniquely reserved destination. The merge requires exactly seven distinct sectors and exact states:
   - coarse: `48,96,48,48,48,48,24`
   - fine: `64,128,64,64,64,64,24`
3. Re-stream every merged cache and publish a schema-2 full-SHA receipt plus immutable completion marker.
4. Do not release cache-only point jobs until the corresponding receipt is independently reviewed. The fine point additionally waits for review of the measured coarse memory envelope.
5. Keep the optional FuzzifiED shim disabled for production points until an end-to-end cache-only point equivalence gate is available. Job 1064 proves the optimized Confs phase, not the complete point calculation.

## Scheduler policy

- Never use `afterany`.
- Each cohort is submitted separately only after a read-only full-data gate accepts all seven terminal artifacts, including the exact successful `exit.meta` phase.
- The submission uses `afterok` only for predecessor controller records that still exist; purged successful records are represented by the immutable artifact gate instead of a fabricated dependency.
- The submitter is fail-closed on any pre-existing destination or recorded merge job, and it releases held jobs only after scheduler metadata validation.

## Verification status before release

- Focused continuation tests: 25 passed, including separate coarse and fine exact-seven full-receipt fixtures.
- Related Bash launchers: syntax checks passed.
- Full local suite before the final fine-only fixture was added: 135 tests run, with 2 inherited optimization-branch failures outside the continuation files and 6 skips. The two failures must remain disclosed; they do not authorize weakening the continuation gates.

## 2026-09-07 fine:00p failure and gated retry (not submitted)

- The old `job 1002` root is immutable forensic evidence: it has exactly six small
  log/metadata files and no cache, checkpoint, completion marker, or other
  resumable numerical state.  The retry is therefore a cold solve of **only**
  `fine:00p` (64 states); no completed sector is repeated and the old root is
  neither changed nor reused as a cache source.
- The retry-specific controller creates unique deployment, control, and result
  roots; submits held; validates the effective Slurm record; creates an
  immutable fine:00p-only replacement-authority record; and only then releases.
  Any controller failure before that marker must leave the held job cancelled.
- The production numerical path remains unshimmed.  Julia 1.11.7 and
  FuzzifiED 1.3.0, direct NFS, 48 allocated physical CPUs, and the original
  numerical arguments are rechecked at runtime.
- Independent capacity review rejected 420/480 GiB on the 512 GiB node because
  aggregate peak is unknown and the remaining headroom is inadequate.  The
  fixed retry mapping is `xeon8488c-1536-0`, one exclusive 48-CPU task and
  768 GiB, with no dependency; it may remain `PENDING(Resources)` until the
  current 1536 GiB job releases.  **No remote retry has been submitted by this
  implementation checkpoint.**
- The cgroup-v2 gate rejects OOM/max events, swap, or bad affinity.  Its
  capacity tiers are green at <=614.4 GiB, yellow at 614.4--691.2 GiB (retain
  evidence but require capacity review), and red above 691.2 GiB (manual
  review; never an automatic argument to shrink memory).

## 2026-09-08 pre-submission verification

- The source task's read-only `00:51 CST` snapshot reports jobs `996`, `1003`,
  `1005`, `1007`, and `1008` running.  Job `1006` is a successful terminal
  sector (`exit_code=0`, phase `n10-coarse-sector-20p-completed`).  There is no
  newly failed sector.  The job-1002 root still has exactly the frozen six-file
  inventory and no numerical cache or checkpoint.
- A real node record uses `Partitions=short,normal,7day,long`; the retry
  preflight now parses the comma-separated field and requires the exact `7day`
  token, rather than relying on a brittle substring.
- Independent retry/provenance review returned `PASS`: there is no known
  production blocker for one held -> audited -> authorized -> released retry
  on `xeon8488c-1536-0` with `768G`, 48 CPUs, exclusive access, seven days,
  no dependency, no requeue, and `nice=1000`.
- Focused retry/merge tests pass `33/33`; all four affected shell launchers pass
  `bash -n`; `git diff --check` passes.  The full local suite runs 144 tests and
  retains only the same two unrelated inherited N67 failures plus six skips.
- No retry job, result root, control root, or deployment existed when this
  checkpoint was written.  Remote deployment still requires a content-exact
  package, remote syntax/test-only gates, and a fresh scheduler/filesystem
  snapshot immediately before the single production submission.

## 2026-09-08 controlled production submission

- At `11:19 CST`, the only active O(5) wave job was fine `00m` job `1003` on
  `xeon8488c-1536-0`; all seven coarse sectors and five other nonfailed fine
  sectors had terminal `exit_code=0` and `sector_gate_passed=true`.  NFS free
  space was 2,846,692,118,528 bytes.  Four reviewed project nodes were idle.
- User authorization to upload the current N=10 implementation was recorded
  before deployment.  Commit `d061be3e9368277525093a058c5fdf744de17970`
  supplied two exact archives: retry SHA256
  `256b7e3637db3f5b9bf8621fb7a71f678eb2f3cf2c636b26c269d6ed52e96164`
  and coarse-merge SHA256
  `8bee29b3a9f78e528fcfb2b388646851db4b8d648b7e95bc90daafffab704cdc`.
  Remote hashes, Bash/Python syntax, and both `sbatch --test-only` gates passed.
- Coarse merge job `1093` was submitted without dependencies on
  `xeon8474c-512-0` (2 CPUs, 8G, 12h).  Its immutable deployment tag is
  `41f96e64138ae54b`; held/released scontrol gates and both receipt manifests
  rehashed successfully.  It reads and hard-links the seven accepted coarse
  caches and never reruns a sector.
- The sole fine `00p` cold retry is job `1095`, deployment tag
  `e2ec702e9ce127ad`.  It is released but `PENDING(Resources)` for the node
  currently occupied by job `1003`: exact `xeon8488c-1536-0`, 768G, 48 CPUs,
  exclusive, 7d, no dependency, no requeue, `nice=1000`.  Its replacement
  authority digest is
  `c815c47c16683279755c022c5ea8062436ca1af0f9f116886f35c0b4aea62ab4`.
  All pre-release and release artifacts rehashed successfully, and the fresh
  result root did not exist before job start.
- The hourly monitor now follows jobs `1003`, `1093`, and `1095` directly in
  this task.  It is read-only and cannot release a point or fine merge.
