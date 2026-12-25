# Independent audit of missing node compilers

**RS2 independent audit — archive integrity passed. The batch remains failed and ineligible for release.**

The evidence binds to commit `32f9deb4fb6018dee7140ca07c55ef339eb17249`.

| Job | Slurm ID | Recorded disposition | Independent checksum verification |
|---|---:|---|---|
| `rse` | 29903 | COMPLETED / SEALED | Passed |
| `rsl0n3` | 29904 | FAILED / FAILED_SEALED | Passed |
| `rsl1n3` | 29905 | FAILED / FAILED_SEALED | Passed |

### Findings

- **Preflight gap.** The archived coordinator checked Python syntax, frozen inputs and Slurm requests. It never invoked the C++ compiler. The archived worker requires `/usr/bin/g++` before entering either streaming calculation.
- **Failure diagnosis.** The recorded missing-compiler failure is consistent with the source and dispositions. I could not independently authenticate the encrypted traceback or confirm the absence of partial internal outputs without decryption.
- **Physical execution.** The exact worker completed a genuine calculation. RS2 must therefore remain classified as a failed physical attempt, rather than a resource-only preflight.
- **Rollback scope.** The coordinator rejects collection when any job fails. All three attempts should remain preserved together and excluded from subsequent acceptance. The successful individual receipt could otherwise be reused by a separately constructed workflow.
- **Blindness.** Both archives contain exactly their expected members. I found no plaintext physical output, worker log, key, prior-result input or embedded target in the inspected materials.
- **Verification weakness.** The failure archiver checks the failed workers’ job IDs and nonzero return codes, but does not independently enforce their runtime task digest, freeze digest, node, or exact internal ZIP membership.

### Verified SHA-256 evidence

| Artifact | SHA-256 |
|---|---|
| `input.tar` | `aa7ff1794f8f873aa392eab95a734b0cbba473e54413286ff612e9de752dc753` |
| `attempt.tar` | `44fa0591e4c002f225230e59dc77b48ac5b8003be63904cfff5e4efe936ce5f9` |
| `manifest.json` | `c09008664651f665bf5d51bde4bb1f4f62d0781a59633e0fa1e4e321dcab8da1` |

I independently reconstructed both tar archives and all three freeze and receipt documents byte for byte. The ciphertext hashes, job identifiers, tested pins and public envelope timestamps agree with the retained records.

**Review limits.** I relied on the dispatcher’s branch verification because Git was restricted. I excluded changed working-tree sources whose hashes differed from the submission manifest. Consequently, the original campaign-specific rollback logic could not be fully verified. No decryption, scientific execution, numerical testing, remote access or writes occurred.

**Recommendation:** Retain RS2 as a closed failed attempt. Require a fresh stage identifier and an actual compiler preflight before further physical submission.

The original attempt is not eligible for use as a successful batch. Only a check that the newly produced explicit output is byte-identical is permitted. Two separately compiled shared objects were rebuilt and verified. A new ABI-only Slurm test uses n=0 and cannot reach the numerical loops.
