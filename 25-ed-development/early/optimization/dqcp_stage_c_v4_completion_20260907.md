# SO(5) DQCP Stage-C v4 completion checkpoint — 2026-09-07

## Outcome

The failed final analysis stage from task `SO5 DQCP 计算 2` was repaired and
rerun without recomputing any N=10 eigensystem or KK shard. Slurm job `1079`
completed with `exit_code=0`; the full-spectrum and projected-OPE child
analyses, the top-level output manifest, and an independent read-only audit all
passed.

- Model scope: `so5_dqcp_sp4_half_filled` (four-flavour SO(5) DQCP).
- Evidence tier of the generated dataset: `numerically_validated`.
- Continuum estimates remain
  `conditional_model_window_LOO_sensitivity`; they are not promoted to
  physical acceptance.
- Remote output root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_post_20260907_dqcp_spectrum_ope_analysis_v4`
- Remote immutable control root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp_spectrum_ope_post_control_20260907_v4`

## Root cause and repair

The validated KK merge ledger is deliberately non-lossy: its 4,284 rows cover
the entire N=6--10 physical spectrum. It contains 1,061 rows inside the
`Delta <= 5.5` saved window and 3,223 retained rows outside that window. The
old extrapolator accepted only IDs of the form `nN_saved_RRRR`, so the first
valid `n6_outside_0001` row caused job `522` to fail.

The repair now:

1. accepts only the two declared ID forms `nN_saved_RRRR` and
   `nN_outside_RRRR`;
2. maps a saved ordinal directly to physical rank and maps an outside ordinal
   to `saved_count + outside_ordinal`;
3. requires target-ID N, CSV N, model ID, Delta window, disposition,
   bootstrap flag, channel absence, and evidence source to agree;
4. requires coverage and the complete atlas to be exactly the same target
   set, rejecting missing, duplicate, unexpected, or misclassified rows;
5. propagates the explicit outside-window classification into the output
   inventory instead of collapsing it into a pending status.

## O(5) optimization experience transferred

- Reuse valid upstream artifacts by proof: jobs `518_8`, `519`, `520`, and
  `521` and their validated products were not rerun.
- Retry only the failed terminal stage under a new writer/result identity.
- Use an immutable payload, full hashes, a submission receipt, and a
  create-only output root.
- Run unit tests, a real-input exact-coverage preflight, and Slurm
  `--test-only` before submission.
- Preserve failed deployments. v2 was not submitted because its test fixture
  tried to write inside the immutable payload; v3 was not submitted because
  its manifest retained pre-rename absolute staging paths. Both have explicit
  `PRE_SUBMISSION_FAILURE` records on the cluster and no calculation output.

## Validation evidence

- Unit tests: `3/3 PASS`.
- Real-input preflight: `4,284 = 1,061 saved + 3,223 outside`, exact coverage.
- Full-spectrum result:
  - inventory: 4,284 unique levels;
  - inside analysis window: 1,061;
  - trajectories: 268;
  - fitted trajectories: 207;
  - fit rows: 1,510;
  - bootstrap candidate edges: 135;
  - disposition rows: 3,432.
- Projected-OPE result:
  - five input sizes, N=6--10;
  - 25 raw/projected rows;
  - 108 fit rows;
  - 12 continuum summaries;
  - 28 bootstrap comparisons.
- No inventory row remains `pending_or_outside_KK_scope`.
- Payload-manifest SHA-256:
  `1e40d80c90a7e863171098c9c9411df24c27913c5be12de3b0fa7341dfab9da4`.
- Output-manifest SHA-256:
  `829e3ce57838dba00376f3f2cb46a5ddf8f61f8b96f3ed6440f693caa74f6bea`.
- Full-spectrum validation SHA-256:
  `1e8d64a1d33bad34b803aec5775b0dea827e702ed36c8c5292896b226489ff58`.
- OPE validation SHA-256:
  `be5331f4cfc943d8000eac74111d67abf5351f9d740d585956f755b374ddc4b0`.

## Selected N=6--10 continuum diagnostics

The preferred value is the linear `1/N` fit over N=6--10. The bracket is the
non-statistical model/window/leave-one-out sensitivity envelope.

| Observable | Preferred value | Sensitivity envelope |
|---|---:|---:|
| `delta_phi` | 0.5814258388 | [0.5765076360, 0.6352316813] |
| `delta_s` | 2.6696644039 | [2.6604076587, 2.7755713185] |
| `delta_t` | 1.4440708934 | [1.4312299561, 1.5851117858] |
| `delta_j` | 2.0000000000 | [2.0000000000, 2.0000000000] |
| `delta_stress` | 3.0001909151 | [2.9996632263, 3.0002372389] |
| `delta_tprime_projected` | 4.1977703647 | [4.1865933626, 4.3267933913] |
| `f_phi_phi_s_projected` | 0.2389398776 | [0.2374369131, 0.2552825029] |
| `f_phi_phi_j_projected` | 0.7732000056 | [0.7717272065, 0.7913404592] |
| `f_phi_phi_t_projected` | 1.2385371276 | [1.2284778054, 1.2395315122] |
| `f_phi_phi_stress_projected` | 0.1748360796 | [0.1733676039, 0.1908437871] |
| `f_phi_phi_tprime_projected` | 0.0903097748 | [0.0892668627, 0.1014434086] |
| `f_s_over_f_t_projected` | 0.1954273848 | [0.1942833328, 0.2079647930] |

The protected-current result is exactly 2 by construction. The stress result
is a useful holdout diagnostic but not independent if later used in a tuning
or normalization choice. The T-prime bootstrap comparison is explicitly
ordered-only and non-identifying. The `f_s/f_t` bootstrap comparison remains
conditional because the full two-point/CG/phase mapping is not established.

## Local artifacts

- `optimization/stage_c_v4/clusterseu_20260907_full_spectrum_ope_post_v4.slurm.sh`
- `optimization/stage_c_v4/submit_stage_c_v4.sh`
- `optimization/stage_c_v4/results/full_spectrum/validation.json`
- `optimization/stage_c_v4/results/full_spectrum/continuum_summary.csv`
- `optimization/stage_c_v4/results/full_spectrum/bootstrap_comparison_edges.csv`
- `optimization/stage_c_v4/results/ope/validation.json`
- `optimization/stage_c_v4/results/ope/continuum_summary.csv`
- `optimization/stage_c_v4/results/ope/bootstrap_comparison.csv`
- `optimization/stage_c_v4/results/control/submission.receipt`

## State delta

```text
COMPLETED: repaired full-ledger coverage parsing; deployed immutable v4;
           submitted and completed Stage-C job 1079; independently validated.
EVIDENCE: child PASS markers, top-level PASS, exact-set audit, full SHA-256 audit.
NEW_CONCLUSIONS: the previous failure was an analysis-interface bug, not a
                 numerical, resource, KK, or OPE-input failure.
CHANGED_ASSUMPTIONS: coverage is the complete 4,284-row ledger, not only the
                     1,061-row saved-window subset.
UNRESOLVED: physical identification and systematic-control questions remain;
            the computed continuum brackets are diagnostics, not confidence intervals.
NEXT_ACTION: inspect scientifically relevant trajectories/OPE systematics and
             decide which candidates merit higher-N, cutoff, or normalization work.
VALIDATION_RUN: PASS (unit, real-input, Slurm test-only, job, independent audit).
CONFIDENCE: high for artifact integrity and declared numerical outputs;
            conditional for continuum/physical interpretation.
```
