# SO(5) DQCP N=10 CFT completion audit — 2026-09-08

## Decision

`NO-HEAVY-ED`: the declared N=10 CFT pipeline is already complete and
numerically validated. No duplicate cluster calculation was submitted.

This is distinct from the N=10/N=11 exact sector census run on
`codex/so5-dqcp-n11-census-scale`: the census is a structural calculation,
whereas the artifacts audited here contain the spectrum, K projection and OPE
results.

## Pipeline evidence

Completed data flow:

 
```text
N=10 sector shards -> exact merge -> independent validation -> postprocess
                    -> Stage-C full spectrum + projected OPE
```

- Final root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_post_20260907_dqcp_spectrum_ope_analysis_v4`
- Final root `SUCCESS`: `status=PASS`.
- Final `exit.meta`: `exit_code=0`, finished
  `2026-09-07T23:37:31+08:00`.
- Full-spectrum validation: `PASS`.
- Projected-OPE validation: `PASS`.
- Ten active N=10 shards all have `SUCCESS/VALIDATED`, `exit_code=0`, and
  rechecked manifests. The failed old job-429 shard is quarantined and was
  replaced by the successful job-518 output.
- All 29 final source-manifest entries and the final output manifest were
  rehashed successfully.

The Slurm job record for Stage-C job 1079 has already been purged and cluster
accounting is disabled. Completion is therefore established from immutable
receipts, markers, manifests and validation outputs, not from `sacct`.

## N=10 finite-size results

- Tuned coupling: `U=1`, `V=-0.9437`.
- Full spectrum: 703 levels.
- Inside `Delta <= 5.5`: 206 levels.
- Retained outside the fit window: 497 levels.
- Maximum Hamiltonian residual inside the analysis window: `7.87e-13`.
- Maximum over all 703 retained N=10 levels: `2.26e-7`, dominated by
  outside-window levels.
- 61 K-projection channel diagnostics pass; all are cutoff-closed, with zero
  Hermiticity error and no nested missing state. Nine channels are explicitly
  marked threshold-sensitive.

| Observable | N=10 value |
|---|---:|
| `Delta_phi` | 0.5852195872 |
| `Delta_S` | 2.8313380189 |
| `Delta_T` | 1.4576554405 |
| `Delta_J` | 2.0000000000 |
| `Delta_stress` | 2.9999976503 |
| projected `Delta_Tprime` | 4.3508467834 |
| projected `f_phi_phi_S` | 0.1911910042 |
| projected `f_phi_phi_J` | 0.7575851750 |
| projected `f_phi_phi_T` | 1.1861770872 |
| projected `f_phi_phi_stress` | 0.1268928738 |
| projected `f_phi_phi_Tprime` | 0.0602687870 |
| projected `f_S/f_T` | 0.1611825133 |

`Delta_Tprime` is an expectation value of the K-projected state with nonzero
energy variance, not an exact Hamiltonian eigenvalue. The projected T-prime
OPE differs by 5.73% from the dominant raw candidate because those are not the
same operator/state; the raw two-state subspace norm remains the appropriate
basis-robust diagnostic.

## Artifact identities

- Final output manifest SHA-256:
  `829e3ce57838dba00376f3f2cb46a5ddf8f61f8b96f3ed6440f693caa74f6bea`
- Full-spectrum validation SHA-256:
  `1e8d64a1d33bad34b803aec5775b0dea827e702ed36c8c5292896b226489ff58`
- OPE validation SHA-256:
  `be5331f4cfc943d8000eac74111d67abf5351f9d740d585956f755b374ddc4b0`
- KK validation SHA-256:
  `f1619db1315531a3397f1989f5ebf0fcb2dbfd12f93e0ede48621adae41636c5`

## Metadata caveat

The final root's `run.meta` still says `RUNNING`, and some older shard
provenance records say `COMPUTED_PENDING_EXTERNAL_VALIDATION`. These are stale
descriptive fields contradicted by later immutable `exit_code=0`, `SUCCESS`,
`VALIDATED`, validation JSON and hash manifests. They should be clarified in a
future metadata-only release, but they do not justify recomputing N=10.
