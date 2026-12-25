# Post-test technical check of the standalone CLI run

## Verdict — Conditional technical acceptance

The **v2.1.0 standalone smoke test passes the available technical integrity checks**. Keep scientific acceptance and release on hold pending the complete authenticated campaign comparison.

### Independently verified

- Slurm receipt records job `30308`, node `epyc7j13-256-1`, `COMPLETED`, exit `0:0`, one task and 2 GiB requested memory.
- Launch and collection receipts agree. The canonical status digest matches.
- All six packaged source files, reconstructed `SHA256SUMS`, native build source, launcher and smoke scripts match their recorded pins.
- The recorded library-rejection and overwrite-protection checks passed.
- Source review found no embedded observations, reference-state inputs, fitted answers or outcome-dependent root selection.

I independently recomputed these SHA-256 digests from the authorized files.

| Artifact | SHA-256 |
|---|---|
| Source ZIP | `a2350dc5a5dca9c72a600779188e4d7d91207808002bf9432e4b260a46575c45` |
| Native library | `5a7bca18f04b75d2a2a9e73d46280375fb3528a8f463c90f94a7a156cb1d0639` |
| Encrypted trial | `93913cc4882e2c34e7570ff0f2bcd10f6a41d6c6ea08fa0ed219faf899b47db3` |
| `cli1.json` | `cfb849bb70dc2a91ec5675e618410b3262cd886df3f059ae603d83cf2fc4c2c2` |
| `cli1_job.json` | `78733afcb1797a8dd8152813b92c2dcd9d240b1482391b1fba4a41db9f63465a` |

### Findings requiring attention

| Priority | Finding |
|---|---|
| **P0** | portable.py:236 (`portable.py#L236`) uses `assert` to reject optimized Python. Optimization removes that guard and the subsequent verification assertions. Use an unconditional runtime guard before release. |
| **P1** | portable.py:184–211 (`portable.py#L184`) checks for a committed campaign review document without authenticating its approval against the exact campaign receipt. Bind the approval, archive, verification record and four campaign waves explicitly. |
| **P1** | portable.py:222–227 (`portable.py#L222`) compares parsed JSON objects and CSV dictionaries. Duplicate keys, numeric type substitutions, signed-zero differences and duplicate CSV headers can evade strict representation checks. Require canonical serialization and exact complete CSV comparison. |
| **P2** | smoke.py:124–131 (`smoke.py#L124`) still leaves eleven CSV columns unchecked. The subsequent full comparison must cover them. |
| **P2** | Cleanup exceptions can bypass the quarantine marker. The collection checks mitigate this by rejecting unexpected directory contents. |

### Required release conditions

1. Authenticate the complete approved `capped1` campaign. Only the `pc_check1` approval was available during my inspection.
2. Verify all nine raw sector records, including every high/low component, counter and provenance field.
3. Verify every study, retained rank, coefficient, diagnostic, flag and missing entry across all declared depths and thresholds.
4. Compare all 72 CSV rows and 22 columns exactly against the authenticated campaign selection.
5. Preserve the comparison evidence and prohibit substitution of standalone outputs for campaign records.

**Blindness preserved.** No decryption, physical data inspection, scientific execution, remote operations or writes occurred. Git access was restricted, so I relied on the dispatcher's branch verification. Scheduler status was checked through supplied receipts. The encrypted artifact's integrity is independently verified. Its plaintext contents and scientific correctness remain unverified.

This technical acceptance only authorizes later authenticated comparison. In response to the findings, the post-launch readback now checks the unoptimized interpreter unconditionally, authenticates the original launcher from commit 9f3edd4, replays the complete independent publication verification, and compares the exact expected JSON and CSV bytes. No scientific release is authorized without that match. The submitted files and raw job remain unchanged.
