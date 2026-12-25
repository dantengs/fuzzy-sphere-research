# Shared segment-operator benchmark

The candidate builds each of the two KK candidate segment operators once per pass, then builds distinct L0→L1 and L1→L0 composite operators. Both directions share the exact ordered segment basis and term objects. Composite recoupling, full-vector actions and all formulas are unchanged. Actions remain serial because the frozen composite kernel changes process-global BLAS settings. No package, kernel, serializer or eigenvectors are changed.

## Representative benchmark

```
julia --project=ENV --threads=64 kk_share_bench.jl N SOURCE OUTPUT REFERENCE_CODE baseline 64 8 64 64 3
julia --project=ENV --threads=64 kk_share_bench.jl N SOURCE OUTPUT REFERENCE_CODE shared   64 8 64 64 3
python compare_share.py A1 B1 B2 A2 verification.json
```

Run A1, B1, B2, A2 as four fresh processes with different empty output paths and identical arguments except variant. Each process performs a cold build and a fresh warm rebuild; no SG is reused between passes. The three random source vectors are deterministic, and input normalization/projection-frame generation always uses BLAS1. Up to 24 saved target vectors are used when available. N8 input lacking L1 uses an explicitly labeled random orthogonal frame; this validates full action and projection arithmetic, not a physical N8 low-state window. N10's saved target vectors provide the representative 24-column projection cost.

N4/N6 require physical saved OPE anchors. Larger representative inputs without all anchors explicitly skip the Gamma0 OPE check; full KK-array checks remain mandatory. Source basis, run, eigenstate sector and package identities are validated. No eigensolver is invoked.

Independent checks replay full-vector projections, image Gram matrices, signed reduced reversal, cold/warm equality, exact input hashes and Gamma0 normalization. They compare both individual candidate images and a large opposite-coefficient numerical-stress combination. That latter combination is **not** an N8/N10 physical calibration.

`phases.toml` separates initial payload SHA checks/deserialization, terms, composite spaces, each SG build, composite assembly, actions, projection, image Gram products, validation, export and explicit GC. Policy is captured at phase entry, with BLAS exit also recorded. The matched core wall sum already includes automatic GC inside each phase; the separate core-plus-cleanup sum additionally includes explicit between-stage GC. HWM cannot be subtracted between phases. Additional identity digest creation and runtime setup remain outside matched core timings; do not interpret summed core timings as whole-process time.

Use same-policy ABBA before thread tuning. Proposed follow-up: native4/8/16/32/64 with BLAS32, then native8 with BLAS1/16/64. Change only one policy layer at a time. The harness accepts action threads separately; an internal action-only sweep was intentionally deferred. Parent deployment controls CPU affinity and memory policy. Cross-hardware performance ratios require separate interpretation, not this same-node comparator.

## Full physical integration candidate

```
TUNED_REFERENCE_CODE=REFERENCE_CODE POSTPROCESS_MODULE_DIR=REFERENCE_CODE TUNED_POSTPROCESS_PROFILE=PROFILE EXT_OPE_RANK2=1 \
 julia --project=ENV --threads=96 candidate_extended_ope.jl N SPECTRUM OLD_FULL_POST NEW_OUTPUT 64
python candidate_verify_extended.py NEW_OUTPUT SPECTRUM OLD_FULL_POST
```

For N6 `.95`, additionally set `TUNED_LOWN_SMOKE=1` and append `--allow-low-n` to the verifier. The integration candidate is a separate copy of original producer `895820a7…`; original source and old outputs stay unchanged. The SG cache is released after the reverse edge, before Gamma0/rank2. Its verifier differs from the original only in the producer filename pin. To compare an already verified baseline and candidate:

```
python compare_candidate_exports.py BASELINE_OUTPUT CANDIDATE_OUTPUT comparison.json
```

## Actual local evidence

`tests/N6_final_ABBA.json`: four fresh N6 processes, full-array scaled difference at most 5.7134400991238006e-18. `tests/negative_verifier_tests.json`: eight corrupted semantic inputs correctly rejected.

`tests/N6_candidate_full/independent_verification.json`: full KK, scalar/tensor Gamma0, rank2, low-K projection and all old leading OPE gates passed. `tests/N6_candidate_comparison.json`: all 90 CSV exports match original N6 output; actual calibrated KK cancellation differences are 2.1321e-16 and 1.8306e-16. Leading S/T14/stress differences are zero.

Local tests shared a workstation and overlapped briefly; their timings establish correctness, not EPYC throughput. N8/N10 and hardware speedups are pending cluster execution. Runtime files and receipts are pinned by `freeze.json`.

The 49GB full basis load is unchanged. A future immutable seg0-only derived snapshot would need its own original payload SHA and coordinate/origin witness; it is deliberately excluded from this A/B experiment.
