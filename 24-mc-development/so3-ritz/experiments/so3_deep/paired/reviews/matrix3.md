# Third synthetic fixture review

## Independent numerical verdict

| Scope | Verdict |
|---|---|
| Matrix3 synthetic fixture | **PASS** |
| Previous numerical1 and matrix2 findings | **Resolved in their specified scope** |
| qc3 resource-only preflight | **No numerical objection** |
| Fully independent production eligibility verification | **HOLD — one concrete diagnostic gap** |

## Evidence independently verified

I reconstructed the launch payload from the whitelisted working files without executing the implementation.

| Evidence | Finding |
|---|---|
| Recorded commit | `268ff23d7b46e6522a37ca7b0762824937ea7d80` |
| Recorded Slurm job | `31143` |
| Exit code | `0` |
| Source SHA-256 | All 12 matched |
| Launch payload | 148,973 bytes, exact digest match |
| Launch command | Exact match |
| Verification callbacks | 2,580, consistent with source |
| Rejected mutations | 33, consistent with source |
| Native builder and both C++ sources | Matched `native1.json` |

**Independently reconstructed SHA-256**

```text
matrix3.json
21ced3de942513c9d87664dd693060924f536cdc4072e78a2f61dd8ce94aa780

Launch payload
e29ab2aaab2a823c21d37c7a7e9aa90368b3e5d76a151d5dad45e05c9154b098
```

## Synthetic coverage

The five ensemble cases account for all reported verification callbacks. The rejection cases reconcile as follows.

| Mutation category | Count |
|---|---:|
| Sampling, representation, provenance and aggregation | 9 |
| Diagnostics and weak Ritz directions | 12 |
| Coordinated report corruption | 3 |
| Coordinated trial/reverse scatter changes | 2 |
| Positive numerical-floor changes | 2 |
| Replica decisions and eligibility | 2 |
| Population corruption | 3 |
| **Total** | **33** |

Both exact counterfactuals requested in matrix2 appear in [synthetic_matrix.py, lines 147–148](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/synthetic_matrix.py#L147). The successful population control, zero-scatter control, positive-floor control and both replica rejection cases are present.

[paired_audit.py, lines 150–186](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/paired_audit.py#L150) independently reconstructs reverse scatter, numerical floor, low-signal flags, bias and Fieller classification. The replica disagreement threshold is independently evaluated.

The original numerical1 requirements for exact component sums, producer metadata binding, extended-precision deflation, diagnostic reconstruction and reverse generalized solves are implemented.

## Remaining concrete integrity gap

**Reverse asymmetry eligibility is unchecked.**

[paired_audit.py, lines 240–255](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/paired_audit.py#L240) derives eligibility using diagnostics reconstructed from the trial observations. Reverse spectral calculations symmetrize the insertion, eliminating antisymmetric discrepancies.

Consequently, a small constant antisymmetric perturbation can remain within the raw matrix comparison tolerance, leave every spectrum and deletion statistic unchanged, yet change the independent asymmetry warning. The replica eligibility comparison inherits this dependency.

The following additional synthetic regression can be placed after the existing replica tests. I have **not executed it**.

```python
skew = altered.copy()
skew[:, 1, 0, 1] = R("1e-9")
skew[:, 1, 1, 0] = -R("1e-9")

draw._near(skew, altered)
assert check_diagnostics._asymmetry(
    skew[:, 1]
)["asymmetry_z"] > 8.

bad("reverse asymmetry eligibility",
    replay_row, n, forged, fake,
    dict(const, S=skew), forged, [])
```

Under the current source, I expect this adverse case to escape rejection.

**Remedy.** Independently reconstruct the asymmetry classification from `rev[k][:,1]` for each sector and batch before recording eligibility. Require agreement with the existing trial classification. Preserve the registered threshold and treat disagreement as a technical verification failure.

## Limitations

- Branch verification relies on the dispatcher. Git and native binary checksum commands could not start, and their approval requests failed.
- I verified source and payload hashes using in-memory checksum tooling. Independent scheduler authentication and stderr contents were unavailable.
- The fixture exercises synthetic matrix operations. Native measurement and explicit production pipelines remain outside its executed coverage.
- I found no evidence of deliberate manipulation or reference-data ingestion.

**Recommendation:** Accept matrix3 as a successful synthetic test and proceed with qc3 resource preflight. Resolve the demonstrated reverse-asymmetry gap before claiming fully independent production eligibility verification.

No scientific calculations, test executions, physical-data access, network operations or filesystem changes were performed. Real-data verification remains pending.

The scheduler status (`matrix3.slurm.json`) was also checked separately. The next fixture tests the reported gap and the two remaining risk flags.
