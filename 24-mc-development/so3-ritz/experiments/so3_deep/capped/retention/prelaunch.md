# Preflight of the adjacent-depth QA job before any submission

**NO-GO for the first Slurm QA job as currently wired.** The mathematical design passes static review. Two engineering issues should be resolved before launch.

### Blockers

1. **Worker environment** — `retention/cluster.py:113–114` launches the system Python without the scientific package path established by `experiments/so3_mc/n12/engine.py:17–18,93–95`. NumPy availability and version are therefore unverified. Use the established environment and enforce its version and precision requirements before computation.
2. **Receipt provenance** — `retention/cluster.py:154–186` allows offline `verify` to create a first receipt from locally supplied files. A fabricated scheduler record could pass those checks. Require an existing trusted receipt for offline verification and restrict initial issuance to authenticated collection.

### Independent review findings

| Check | Assessment |
|---|---|
| Min–max argument | Pass. The second-root bound correctly projects both preceding roots and checks retained mass. |
| Independent reconstruction | Pass with qualification. Separate archive parsing, Decimal contractions and an alternative small-pencil solution provide meaningful independence. Both implementations still rely on binary64 metric eigenspaces. |
| CSV ordering | Pass. Both implementations enumerate the same 1,680 rows and 17 columns. |
| Unpaired roots | Pass. Available energies are retained, diagnostic fields remain empty and no rise flag is invented. |
| Archive isolation | Partial pass. The worker payload excludes reference matrices and unrelated observables. Filesystem isolation is weaker than the established cluster worker. |
| Precision | Conditional pass. `independent.py:238–239,281–283` can falsely reject a valid archived flag because subtraction and addition thresholds can round differently. Preserve the original `new > old + T` predicate consistently. |
| Software compatibility | The independent verifier requires Python 3.10+ for `zip(strict=True)`. Confirm the local verifier environment separately from the Python 3.9 worker. |

The numerical tolerances and original physics definitions should remain frozen.

**Review scope:** All three retention sources were inspected and confirmed unchanged during review. I cross-checked the approved mathematical definitions, archive schema, original spectrum implementation and cluster environment sources. Git verification relied on the dispatcher because local Git access was restricted.

No archive, physical outcome, log or numerical data was inspected. No scientific code was executed and no files were changed. Actual raw-outcome verification remains outstanding and is mandatory after the first authorized job.
