# Independent review of job isolation and original numerical predicates

**GO for the first small Slurm projection job**, using a fresh ticket and `run` mode. Approval is limited to this test. Disclosure remains blocked pending independent post-test verification.

| Review item | Verdict |
|---|---|
| Worker Python and site paths | PASS |
| BLAS thread controls and extended precision | PASS |
| Offline immutable receipt requirement | PASS |
| Original threshold comparison | PASS |
| Min–max derivation and implementation | PASS |
| Independent reconstruction | PASS with qualification |

The min–max argument is correct. The second-root bound uses both preceding roots, projects their span into the retained space, and checks positive retained mass before solving the generalized pencil. The independent implementation uses Decimal contractions and a separate small-pencil calculation. Both implementations retain binary64 metric eigenspaces.

**Remaining provenance risk.** In `retention/cluster.py:128–136`, an existing remote `slurm.json` bypasses live scheduler interrogation. A fresh `run` creates an exclusive directory, which mitigates this risk. I would withhold approval for first receipt issuance through `collect` using cached scheduler evidence without independent authentication.

The worker checks effective BLAS thread counts after computation. Its receipt records thread counts but omits BLAS library identity and hashes. This is a reproducibility limitation.

**Verification scope.** I inspected the authorized source, plan, prelaunch rejection, publication receipt and approval, and confirmed consistent repeated reads of the four retention files. Git and SHA-256 command approval requests failed, so branch and commit identity rely on the dispatcher's verification of `7c1e77a`. Installed package versions likewise rely on the dispatcher.

No scientific code was executed. No archives, logs, physical outcomes or MC data were accessed. No files were changed. Independent raw-outcome verification remains mandatory after the job.

The first submission will use run with the exclusive retention1 ticket. Cached collection cannot be used for first approval without an additional scheduler check. Software, threshold and projection choices are otherwise unchanged.
