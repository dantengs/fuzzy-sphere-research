# Second matrix and counterfactual checks

## Independent numerical review — matrix2

**Synthetic fixture: PASS.**
**qc3 resource-only preflight: no numerical objection.**
**Production numerical clearance: HOLD pending one remaining verification gap.**

### Evidence independently verified

| Item | Finding |
|---|---|
| Recorded commit | `da7021756b7fe01711ef49c013e6dc09bd62a806` |
| Recorded Slurm job | `31133` |
| Exit code | `0` |
| Source SHA-256 | All 12 matched |
| Reconstructed launch payload | 145,437 bytes, exact digest match |
| Launch command | Exact match |
| Verification callbacks | 2,064, consistent with source |
| Rejected mutations | 27, consistent with source |
| Native builder and both C++ sources | All matched `native1.json` |

Independently reconstructed SHA-256 digests

```text
matrix2.json
8d17cf43aac8c6dbfdd54c00acebc2247e7c9d0f053ec457d5ef8a3a285ed722

Launch payload
f07bc5602e4c1a2f5aaa0fcbe69b55d8d332be1f4dc365900cb92d5a91e840e7
```

The four synthetic ensemble cases account for the reported callback count. The rejection cases comprise nine sampling, representation and provenance mutations, twelve diagnostic and weak-direction mutations, three coordinated-report mutations and three population mutations.

### Resolution of previous findings

| Finding | Assessment |
|---|---|
| Independent reverse reconstruction | Implemented, with the sensitivity limitation below |
| Exact stored component sums | Resolved |
| Frozen producer metadata binding | Resolved |
| Extended-precision deflation | Resolved |
| Complete diagnostic reconstruction | Resolved |
| Exact per-deletion replay | Resolved for unchanged raw observations |
| Population null support and independent reconstruction | Resolved in source, with negative synthetic coverage |

### Remaining blocker — coordinated raw observation changes

[synthetic_matrix.py, lines 123–146](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/synthetic_matrix.py#L123) constructs a constant ensemble and a coherently perturbed ensemble whose eligibility classifications differ.

The fixture verifies that replacing the report while retaining the original trial observations is rejected. It also verifies that replacing both trial and reverse observations coherently succeeds.

**One combination remains untested:** replacing the trial blocks, their stored layers and their report together while retaining the original independent reverse observations.

[decision.py, lines 36–55](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/decision.py#L36) performs exact replay against the trial blocks. [paired_audit.py, lines 150–166](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/paired_audit.py#L150) compares reverse uncertainties with an absolute tolerance floor of `2e-6`. It does not independently enforce agreement of the scatter and numerical-floor classifications.

Consequently, the coordinated perturbation can satisfy exact trial replay and remain within the reverse comparison tolerances while changing eligibility. Exact component addition also remains satisfied when the layers and blocks change together.

I recommend adding these two rejection cases to the existing fixture, immediately following its coordinated-report tests.

```python
bad("trial shift with unchanged reverse",
    replay_row, n, forged, fake, const, tab)

bad("hidden scatter with unchanged reverse",
    replay_row, n, tab, row, dict(const, S=altered), forged)
```

These are proposed regression checks. I did not execute them.

**Remedy:** Independently classify zero scatter and the numerical floor using the reconstructed reverse deletion ratios, then require agreement with the trial classification. Derive the final floor and replicate decisions from independently reconstructed statistics. Preserve disagreements as technical verification failures without changing the preregistered scientific thresholds.

### Additional observations

- The generalized Ritz checks, shared deletion identities, covariance propagation and population reconstruction are consistent with the mathematical design on inspection.
- Add a successful unmodified `population()` control alongside its rejection tests.
- The campaign currently lacks a mechanical dependency on the matrix2 receipt and its independent approval.
- I found no evidence of reference-data ingestion, outcome-dependent selection or deliberate manipulation. The blocker describes a prospective verification vulnerability.

### Evidence limitations

Git and native binary checksum commands were unavailable because the execution environment could not start them and escalation requests failed. Branch verification therefore relies on the dispatcher. I independently verified the text-source and payload hashes using in-memory checksum tooling. The native library digest remains independently unverified in this review.

The receipt is internally consistent. Independent scheduler authentication and inspection of the nonempty stderr digest's contents were unavailable. The fixture covers synthetic matrix operations and does not exercise the complete native or explicit measurement pipelines.

**Recommendation:** Preserve matrix2 as a successful synthetic test. Close the remaining reverse-side decision gap and obtain a fresh independently reviewed synthetic receipt before production measurements.

No scientific calculations, tests, network operations, filesystem modifications or physical-data access were performed. Real-data verification remains pending.

The last two fixture extensions are applied to the audit-only reverse observations. Both zero scatter and the positive numerical floor now have separate adverse tests. Two cross-replicate adverse cases test the independently reconstructed decision. The scheduling command for job 31133 was confirmed via the separate Slurm record while retained by the scheduler. The raw uncertainty rule is unchanged.
