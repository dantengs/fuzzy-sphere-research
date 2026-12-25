# Frozen byte export and isolated preparation

These tools never import or execute MC, ED or audit code. They do not upload files, submit Slurm jobs, select scientific parameters or replace final independent review. All source exports come from explicit full Git commits and file whitelists; uncommitted worktree edits are ignored.

## Local freeze

Use [freeze-spec.example.json](freeze-spec.example.json), which contains the coordinator-supplied candidate commits, exact deployment whitelists, common contract digest and role resource declarations. Final independent review filenames remain explicitly REQUIRED. Replace candidate commits only with the final reviewed versions. Role file lists are mandatory and never discovered automatically. The generic structure is:

The example MC/audit pin is `1f211a6aad347f185139c47fbc4b975ece8b99f1` and ED is `7d2aec4ec5b12ee0922cb7548e6af9d299587bce`. The coordinator supplied `source-clearance.md` for these exact pins. The final infrastructure review path remains REQUIRED; these tools do not interpret either review as authorization to submit.

```json
{
  "mc": {
    "repo": "ABSOLUTE_MC_REPOSITORY",
    "commit": "FULL_REVIEWED_MC_COMMIT",
    "files": ["PATH/supervisor.py", "PATH/worker.py", "PATH/other_required_mc_module.py"],
    "entry": "worker.py"
  },
  "ed": {
    "repo": "ABSOLUTE_ED_REPOSITORY",
    "commit": "FULL_REVIEWED_ED_COMMIT",
    "files": ["PATH/reference.py", "PATH/sealed.py"],
    "entry": "sealed.py"
  },
  "audit": {
    "repo": "ABSOLUTE_AUDIT_REPOSITORY",
    "commit": "FULL_REVIEWED_AUDIT_COMMIT",
    "files": ["PATH/check.py"]
  },
  "synthetic_tests": {
    "mc": {"repo":"ABSOLUTE_MC_REPOSITORY","commit":"FULL_REVIEWED_MC_COMMIT","files":["PATH/test_synthetic.py"]},
    "ed": {"repo":"ABSOLUTE_ED_REPOSITORY","commit":"FULL_REVIEWED_ED_COMMIT","files":["PATH/test_sealed.py"]}
  },
  "reference": {"mc_path": "PATH/REFERENCE.md", "ed_expected_sha256": "INDEPENDENTLY_REGISTERED_COMMON_CONTRACT_SHA256"},
  "plan_path": "PATH/PLAN.md",
  "runtime_inventory": "ABSOLUTE_RUNTIME_INVENTORY_JSON",
  "reviews": ["ABSOLUTE_FINAL_REVIEW_MD", "ABSOLUTE_FINAL_OPS_REVIEW_MD"],
  "deployment_resources": {
    "mc": {"partition":"normal","cpus_per_task":1,"memory":"4G","walltime":"12:00:00"},
    "ed": {"partition":"normal","cpus_per_task":1,"memory":"2G","walltime":"01:00:00"},
    "audit": {"partition":"normal","cpus_per_task":1,"memory":"2G","walltime":"01:00:00"}
  }
}
```

```text
python -B freeze_bundle.py --spec FINAL_SPEC.json --output NEW_BUNDLE_DIRECTORY
```

The parent of the new bundle directory must exist. The command refuses an existing bundle directory or sibling `.tar`. It exports flat MC/ED roles, a separate audit snapshot, committed REFERENCE bytes checked against the independently registered digest, the committed PLAN, runtime/review evidence and these deployment tools. An optional committed ED `reference.ed_path` can instead provide the contract bytes for direct comparison. ED receives only `reference.py`, `sealed.py` and the same reviewed `supervisor.py` as MC. Output reports contain hashes and paths only.

Keep the reported `bundle_sha256` and `archive_sha256` in the submission record. Transfer and archive extraction are intentionally separate actions; this tool never does them. Extraction must be into a fresh staging directory and preserve the verified file inventory. The tar contains regular files only and paths relative to the bundle root.

## Remote preparation after final approval/review

Run the exported copy using the dedicated interpreter. Supply a JSON file whose contents are exactly the frozen spec's `deployment_resources` object. It is compared for exact equality with the bundle mapping. No resource budget is inferred from source code. The example resources above were supplied by the coordinator from the frozen PLAN, not selected by these tools.

```text
/nfs/work/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s STAGED_BUNDLE/tools/prepare_remote.py --bundle STAGED_BUNDLE --bundle-sha256 RECORDED_BUNDLE_SHA256 --run NEW_ABSOLUTE_RUN_DIRECTORY --resources-json STAGED_BUNDLE/evidence/deployment-resources.json --submitted-label FROZEN_SUBMISSION_RECORD_ID
```

The run's parent must exist. The preparation verifies bundle bytes and actual runtime module versions/paths, then creates a new mode-0700 run. Existing paths are refused. It creates independent Fernet keys through the established library, writes exactly 44 bytes per role with mode 0600, and reports only their digest identifiers inside private manifests. No key is printed. Keys, scheduler fallback streams, receipts and attempts have separate directories. Source directories contain precisely their manifest's flat file inventory; manifests remain outside them. The audit snapshot is copied but never run.

The generated scripts are for two ordinary non-array jobs. They set `GK_JOB` from actual `SLURM_JOB_ID`, check deployment byte hashes, open the role key file on descriptor 3 without `echo`, and run the existing supervisor with the role manifest. Both Slurm streams stay inside the role's private directory. `PREPARED.json` records manifest hashes, resource declarations, runtime identity and script paths. Preparation does not call `sbatch`.

The `submitted` manifest value is the frozen submission-record identifier, not a future job number. After the coordinator submits jobs, save `sbatch --parsable` output separately, bind it to PREPARED/manifest hashes, and reconcile the supervisor's actual Slurm allocation with that record. The launcher rejects arrays; use the two generated scripts without `--array`. Audit resources are recorded, but no audit job is generated or run.

## Allocated-node preflight

The coordinator can place the following command in an independently submitted infrastructure-only job with both scheduler streams directed to a pre-created private directory. This tool never submits that job:

```text
/nfs/work/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s STAGED_BUNDLE/tools/node_preflight.py --bundle STAGED_BUNDLE --bundle-sha256 RECORDED_BUNDLE_SHA256 --output NEW_PRIVATE_PREFLIGHT_DIRECTORY
```

It requires a non-array Slurm allocation, checks the exact runtime, performs import-only checks with exact module-origin assertions in separate MC/ED snapshot copies, calls only the permitted `transport.preflight()` library probe, and exercises copied supervisors with wholly synthetic workers, synthetic descriptor-3 keys and an expected manifest rejection. The ED dummy implements the registered ordered stage-callback protocol. Synthetic launcher timeouts terminate and reap their process group; private fixture directories remain available after failures.

The explicitly pinned `test_synthetic.py` and `test_sealed.py` are exported under `tests/mc` and `tests/ed`, never in production source roots. Preflight runs them in separate fixture roots. MC uses only the audit snapshot and blocks all module-defined model functions before importing tests; ED's fixture contains no real reference kernel. No model function or real role main is invoked. Import/regression subprocess streams and all diagnostic details are sealed locally; only a fixed process status and sealed digest are printed. Its private `custody.key` is never printed. Early bootstrap failures still require private scheduler stderr. The allocated-node preflight itself has not been run by this tools author.

## Boundaries and remaining coordination interfaces

- Final commit IDs, full role whitelists, common REFERENCE paths, PLAN path and final review files remain coordinator inputs. A nonempty review file is packaged as evidence; these tools do not decide whether its judgment is approval.
- The final exported supervisor/ED worker must already pass independent infrastructure review. These tools do not repair or override their behavior.
- `runtime-inventory.json` must have `executable`, `modules` (NumPy/SciPy/cryptography version and path) and `pth_sha256`, matching the dedicated interpreter. Compute-node verification is a separate required step.
- Resource values are syntactically validated and required to equal the frozen deployment mapping. The coordinator must verify that mapping's correspondence to the frozen plan; no physical plan is parsed or interpreted.
- Scheduler fallback files are private, not automatically encrypted by preparation. Custody must preserve/seal them on failures; do not display their contents to a blind operator.
- No resume, cancellation, job monitoring, collection, decryption, audit execution or release is implemented here. New attempts require distinct run directories and the frozen retry policy.
- A preparation failure can leave a partial private directory. It is deliberately not overwritten or automatically deleted; inspect only infrastructure-safe metadata and use a new run path for any retry.
- MC and ED use independently authored code, separate snapshots and independent keys, but run under the same cluster account `researcher`. This is workflow/custody separation, not separation by Unix accounts or a security boundary against that account. Do not claim stronger isolation.
- The example explicitly packages `CUSTODY_SCOPE.md` alongside review evidence. Its bytes are covered by the full bundle digest in each role manifest's `image`. The original common REFERENCE bytes remain unchanged. The procedural scope requires no cross-reading and no numerical output disclosure to the coordinator before both locks and independent audit; the scope document is authoritative for this deployment.

## Pure synthetic test

```text
python -B test_deployment_tools.py
```

The test creates its own temporary-purpose synthetic Git repository under this tools directory and tests byte export, role separation, overwrite refusal, digest verification and rendered descriptor/scheduler bindings. It never runs a worker or accesses the cluster. Synthetic resource strings in the test are test fixtures, not production recommendations.

`test_launcher_integration.py` additionally exports only the pinned supervisor/sealed infrastructure and runs them against wholly synthetic workers in Linux. It accepts explicit repository/commit arguments. For Windows-managed Git worktrees, first use `--export-only` on Windows, then run the same test under WSL with `--fixture EXPORTED_DIRECTORY`; the latter checks the exported byte hashes and avoids interpreting Windows Git metadata in Linux. It does not export any scientific implementation.
