# Independent source ZIP and CLI guard checks

**Conditional clearance for the blind N = 3, 4, 5 Slurm smoke test.** No scientific clearance yet.

### Independently verified

- All seven ZIP entries passed CRC, structural and byte-for-byte verification against the worktree and manifest. No unexpected files or trailing payload.
- The native library matches `native3.json`, including the source and build-script bindings.
- All five CLI guard records match independently reconstructed stdout and stderr hashes and expected exit codes.
- Source review found no embedded observations, fitted answers, reference-state inputs or result-dependent root selection.

### Verified SHA-256 pins

| Artifact | SHA-256 |
|---|---|
| Source ZIP | `a2350dc5a5dca9c72a600779188e4d7d91207808002bf9432e4b260a46575c45` |
| `orbit.so` | `5a7bca18f04b75d2a2a9e73d46280375fb3528a8f463c90f94a7a156cb1d0639` |
| `smoke.py` | `8cbe62888a41b1a34a2528ea301b8a1a1c7ebb0eb1e0d2a249791ae541bea025` |
| `smoke.sh` | `6dc5d5de0552faeeaa45788c46ef7d7fabf3ba4a2f709521407994960a4f0c6a` |

### Findings and conditions

- `smoke.py:124–131` leaves eleven CSV columns unchecked, covering ranks and residual diagnostics. Require complete independent verification after execution.
- `smoke.py:55–70` does not mark cleanup exceptions as quarantined. Treat any incomplete attempt as quarantined.
- Use the verified pins, an unoptimized interpreter and a fresh private job directory. Preserve independent verification of the sealed output before further acceptance.

The comparison design appears fair within its declared variational restrictions. The two summation paths share implementation components, so the separate explicit comparison remains important.

Git inspection was restricted, and I relied on the dispatcher's branch verification. CLI evidence was verified through recorded hashes, without rerunning commands. No physical data, scientific execution, cluster operations or writes occurred. No raw smoke outcome is available for verification yet.

The launch uses a single fresh 0700 directory and retained pinned inputs. Only a completed 0:0 job with the exact allowed files may be collected. Every other job is treated as quarantined, regardless of whether a disk marker could be written. All raw moments, every channel study and all 72 complete CSV rows must also match the independently audited campaign at release. No standalone value can replace a campaign result.
