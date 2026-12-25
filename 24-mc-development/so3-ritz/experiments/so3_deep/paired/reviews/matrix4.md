# Fresh numerical review and matrix fixture matrix4

## Independent numerical review — matrix4

| Scope | Verdict |
|---|---|
| Synthetic fixture and receipt integrity | **PASS** |
| Previous `numerical1` findings | **Resolved** |
| Matrix2 coordinated corruption cases | **PASS** |
| Matrix3 reverse-asymmetry concern | **Resolved** |
| Two additional fixed-direction diagnostics | **PASS** |
| qc3 scheduler preflight | **No numerical objection** |

I found no remaining numerical blocker within the registered verification scope.

### Independently verified evidence

I reconstructed the launch payload directly from the whitelisted working files, including the ordered Base64 source dictionary, hash dictionary and remote driver, without executing the implementation.

| Evidence | Finding |
|---|---|
| Recorded commit | `e986fe8f56403f11c7dac92ac668cba291a31982` |
| Slurm job | `31147` |
| Scheduler state | `COMPLETED` |
| Exit status | `0:0` |
| Source SHA-256 | All 12 matched |
| Launch payload | 153,057 bytes, exact digest match |
| Launch command | Exact match |
| Verification callbacks | 2,580, consistent with source |
| Rejected mutations | 36, consistent with source |
| Native builder and both C++ sources | Matched `native1.json` |

**Independently reconstructed SHA-256**

```text
matrix4.json
36c729afa4d96c1edae25d8a0de3555904ef7f1e6b87a26cae35ad685b6141e7

matrix4.slurm.json
7788a99b45427f8d96981294e94fa6307fc56a2f0d9ff98d97fa765b7efe66b8

Launch payload
1591699e7a40fa22eddc0123dce97c3226ab82fae56cd0fc2671c7233a4b2e08
```

The launcher requires NumPy 2.0.2, SciPy 1.13.1, single-threaded Haswell BLAS and source integrity checks before and after execution.

### Synthetic coverage

The five ensemble cases account for all reported verification callbacks.

| Rejection category | Count |
|---|---:|
| Sampling, representation, provenance and aggregation | 9 |
| Diagnostics and weak Ritz directions | 12 |
| Coordinated report corruption | 3 |
| Coordinated trial/reverse scatter changes | 2 |
| Positive numerical-floor changes | 2 |
| Replica decisions and eligibility | 2 |
| Reverse asymmetry, rank margin and separation | 3 |
| Population corruption | 3 |
| **Total** | **36** |

Both exact counterfactuals requested in matrix2 are present in [synthetic_matrix.py, lines 147–148](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/synthetic_matrix.py#L147). The successful population control, zero-scatter control, positive-floor control, successful replica comparison and both adverse replica cases are also present.

### Resolution of the reverse diagnostic concern

[paired_audit.py, lines 190–235](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/paired_audit.py#L190) independently reconstructs all three diagnostic classifications from reverse observations.

| Diagnostic | Verified implementation |
|---|---|
| Asymmetry | Unsymmetrized insertion, registered numerical guard and strict eight-standard-error threshold |
| Rank margin | Reverse metric spectrum and fixed-direction fluctuations at the retained boundary |
| Separation | Reverse generalized energies and adjacent fixed-direction influence differences |

The reverse classifications must agree exactly with the verified archived flags.

[synthetic_matrix.py, lines 163–182](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/synthetic_matrix.py#L163) contains all three requested regressions. The asymmetry case exercises full row replay. The other two exercise `reverse_diagnostics` directly, with both rejection and successful corrected-flag controls.

The Gram perturbation explicitly requires both rank-margin and separation warnings. The insertion perturbation requires the separation warning alone.

The registered thresholds remain unchanged.

### Previous numerical hold

All four findings in [numerical1.md](numerical1.md) are addressed.

- Reverse contractions independently reconstruct sampled blocks, generalized spectra and deletion uncertainty. Stored component sums require exact equality.
- Producer metadata and measurement digests are checked against frozen inputs.
- Extended-precision deflation preserves high and low words, with exact inactive-column and subsequent-chain checks.
- Complete archived diagnostics undergo independent reconstruction.

The reverse uncertainty verifier separately checks scatter, numerical floor, signal thresholds, bias and Fieller classification. Replica eligibility and the four-standard-error disagreement decision are independently checked.

I also verified the planned producer and audit wiring across all four size groups.

### Limitations and integrity assessment

- The receipt records aggregate rejection counts. Individual rejection causes lack separate authenticated records.
- The frozen cross-orientation tolerance permits small numerical differences within the same eligibility classification. Exact trial replay and independent classification substantially constrain coordinated corruption.
- Both native orientations share recurrence and rotation machinery. The independent explicit implementation applies through N=6.
- Git verification relied on the dispatcher. Native binary checksum commands could not start, and escalation requests failed. I independently verified the builder and source hashes only.
- The separate Slurm record agrees with the fixture receipt. Independent live scheduler authentication and stderr contents were unavailable.

I found no evidence of deliberate manipulation, reference-data ingestion or outcome-dependent selection.

**Recommendation — accept matrix4 and proceed with qc3 resource preflight.** The dispatcher can complete the separate freeze and scheduler-receipt binding.

No scientific calculations, test executions, physical-data access, network operations or filesystem modifications were performed. Real-data verification remains pending.

Resource evidence and status are bound in the scheduler record (`matrix4.slurm.json`). One CPU per task was requested, with a one-thread limit. Two logical CPUs were allocated by Slurm. The synthetic workload did not measure physical states.
