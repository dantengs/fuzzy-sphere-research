# Delta-S export hotfix and recovery audit — 2026-12-07

Only production-code change: `delta_s_chain_data.py` validation. No writer,
checkpoint schema, sampler, C++ binary, Step 1/2/refine script or historical
output was changed. No remote command or Slurm submission was executed.

## Exact acceptance rule

Let T be checkpoint metadata theta, L its positive integer slice count, and
d = float(T/L). Require finite positive T, `corr.dt == d`, and

```
corr.theta in (T, float(L*d))
abs(corr.theta - T) <= math.ulp(T)
```

This is an exact two-value whitelist, not `isclose`. The additional one-ULP
bound is sufficient for all 70 designs and tighter than two ULP. It rejects
1e-12 and four-ULP changes, incorrect dt, and nonfinite values. Integer metadata
comparisons remain strict. No accepted metadata value is rewritten.

All 70 designs through JSON and stages 800/1600/2400 passed. Exactly these six
have the expected one-ULP roundtrip difference: N32/g0.70, N20/g0.30,
N08/g0.70, N16/g1.00, N16/g4.00, N20/g1.10.

## Audit findings

| Item | Verdict | Evidence / boundary |
|---|---|---|
| theta export | FIXED | Exact two-value rule above; original bytes retained |
| g, dt, step, bridge parameters, taus | PASS | All70 JSON roundtrip, checkpoint metadata and three-stage tests; no other mixed-theta equality found |
| Cross-stage dictionaries | PASS | Existing writers unchanged, so each stage reconstructs identical corr metadata; no broad tolerance introduced |
| done_sweeps equals target | PASS | Real Python g1/g4 recovery: zero sampler calls, NPZ SHA unchanged, missing stage exported, later fields/weights/exponents/singlet numerator bit-identical to continuous run |
| Cross-task execution_identity | PASS | Distinct old/new hashes coexist in analyze_campaign; real two-task test writes all reports |
| Same-task execution_identity | CAVEAT | Deliberately strict, even failed manifests with no completed outputs. Archive reviewed failed manifest before recovery; old completed tasks at resume-to4800 also remain blocked until an explicit provenance migration |
| fss_lmax2 at N8..32 | PASS | All7 sizes, five windows, exact dyadic and paired JK tested; zero denominators become unavailable/null, not exceptions |
| g4 and stride1..4 | PASS | Existing geometry/full GEVP tests plus real Python g4 recovery and all70 raw-pack benchmark; Linux native path still needs compatible-host verification |
| Locks | CAVEAT | SIGKILL may leave both runner and checkpoint locks; never remove based on PID alone across nodes |
| lambda_pi2 near cancellation | CAVEAT | Truncated lmax2 denominator may be tiny but nonzero, producing a huge finite diagnostic. It is not used in Delta-S primary acceptance; no Step1 change made |
| Fresh/resume channel ordering | PASS | JSON step_map keys and covariance channel ordering can differ; consumers align by channel labels, not list position |

The real recovery tests use small stages 2/4/6 and real samplers, exercising the
same equality branch as 800; all70 production-sized metadata checks use
800/1600/2400. Zero new sweeps does not mean zero I/O: loading 256 checkpoints
and recomputing summaries still consumes time and memory.

## Analysis cost and disk

Measured full70 synthetic microbenchmark: each point has256 chains, its actual
worker partition, geometry and focus9 raw arrays. One subtract_cumulative call
per point totals **28.810s**, max **0.732s**; measured process peak **97.914MiB**.
The analyzer's approximately eight raw reconstruction passes imply ~3.84min by
linear extrapolation, excluding GEVP, FSS, JSON and NFS I/O. This is not a full
end-to-end analysis runtime or a guarantee for job23105. The analyzer holds one
task's raw stages at a time; no 70-checkpoint residency was found.

All70 checkpoint field payloads total **227.566GiB** exactly. Correlator arrays
add0.0814GiB; unreduced2400-row histories <=0.9613GiB. With wide auxiliary,
exact-string and cumulative-JSON allowances, engineering budgets are
**351.437GiB steady / 702.875GiB extreme simultaneous replacement**. These fit
within the user-reported3.1TiB free space, but exclude logs, manual backups,
orphan temporary files and arbitrarily large exponent strings. They are not
measured remote usage. Three-stage synthetic compressed raw packs total0.5114GiB;
this is not the size of complete result JSONs.

Reproducible benchmark: `cluster/audit_delta_s_resources.py`; recorded results:
`campaigns/delta_s_validation_20261207/resource_audit.json`.

## Local verification

- Python3.14 all `test_delta_s*.py`: **137 passed, 1 native skipped,
  387 subtests passed**,32.79s.
- Python3.9.25: all Delta-S Python files `py_compile` passed; six unittest
  modules **34 passed, 1 native skipped**,32.78s, NumPy2.0.2/SciPy1.13.1.
- No C++ rebuild, remote checkpoint inspection, or production rerun was done.

## Remote recovery procedure (operator executes, not this agent)

1. Save old module SHA and a backup, then synchronize **only** the fixed
   `cluster/delta_s_chain_data.py` to both v4/v3 trees. Do not rewrite corr_meta,
   change geometry, overwrite NPZ files, or restart the ten unaffected jobs.
   Their loaded code/old identity can coexist with new pending jobs.
2. Wait until the affected original job has definitively exited. Confirm all
   expected chunks have `done_sweeps==800`, `done_warmup==true`, and no
   cum0800 JSON exists. A lightweight np.load of meta_json is sufficient;
   do not load or transform the final_fields arrays for this check.
3. Keep execution_identity strict. For an affected manifest only after checking
   `status=='failed'` and `completed_stages==[]`, archive it to a task-specific
   recovery directory, together with old/new module hashes and the patch reason.
   Retain every checkpoint. If locks survived, inspect both
   `.<tid>.runner.lock` and `checkpoints/<tid>/.so5_ckpt.lock`; archive them only
   after confirming no Slurm job/process owns this task. Cross-node PIDs alone
   are not sufficient evidence.
4. Reuse the **original task's working tree, architecture, worker count and
   submission command** from submission_receipt.json. The runner first requests
   sweeps800 and exports without sampling, then continues1600/2400. Do not rerun
   the whole submitter, reset the checkpoint, or change the seed.
5. If recovery gets new Slurm IDs, the original afterany analysis dependency
   will not automatically include them. Run analysis again after both recoveries
   finish, or explicitly arrange a new afterany analysis dependency. Early
   analysis is safe but reports missing points and returns2.

Example task command, inside the original allocated node and ISA checkout:

```bash
OPENBLAS_NUM_THREADS=1 "$PQMC_PYTHON" -B -u cluster/run_cpp_delta_s_scan.py \
  --out-dir "$PQMC_OUT_DIR" --task-id ds_N32_g0.70
```

For a future completed old task's `--resume-to4800`, do not silently drop or
edit execution_identity. Review that only this validation patch differs,
preserve the old manifest and all stage hashes, and record an explicit
operator-approved migration before restarting. No automatic bypass was added.
