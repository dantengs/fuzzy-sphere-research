# Independent direct-estimator audit supplement

## Freeze before any test

Freeze the complete direct.json object, the producer sources, the
mechanically transformed states.py, direct_verify.py, the launcher,
the audit procedure and the interpretation rules together.

The producer must construct the S2 kind before its missing-rank return.
Use ordered_scalar_ritz_separation for S2 at every availability state.

For sampled statistics with identical deletion values, use the common
deletion value as the jackknife center and exactly zero empirical SE.
Compute the bias from that center. Do not count a constant deletion
sequence as positive stochastic replication evidence.

In direct.compare require both nonzero SE and nonconstant deletions
in each sampled replica before setting stochastic_replication true.

The producer and validator both use the exact constant-deletion center.
The validator also checks this arithmetic with a separate centered sum.

## Isolation and resource contract

Run dmain and drep as separate producer jobs and audit them in separate
fresh workers with separately pinned inputs.

Require each auditor to use the same physical node and numerical runtime
as its corresponding producer. Bind node identity through the immutable
scheduler receipts. The current raw schema cannot prove producer node
identity on its own.

Use one CPU, one thread in every numerical runtime, at most 6 GiB and
at most 100 minutes per audit. Do not extend, substitute or pool runs.

Provide the auditor with the frozen allowed code, raw.npz and
summary.json for its assigned label. Do not provide other MC data,
reference calculations, historical summaries or ED modules.

Capture stdout, stderr, exceptions and the complete audit directory
inside the sealed boundary. Retain failed audits and interrupted attempts.
An initial FAILED audit record is written before replay. Interrupted
workers never qualify as completed audits.

## Independent checks

Reconstruct all 256 group seed tuples per job. Verify the entire rounded
proposal grid, positive support, integer cell masses and all recorded
keys, probabilities and moment arrays by exact byte comparison.

Replay sparse construction and contraction using the pinned producer
kernels. Establish their mathematical correctness separately through
the independent small-system CAR and contraction controls.

Independently reduce the signed and absolute contributions, repeat
every paired whole-group deletion, reconstruct every metric and ordered
root, and verify all reported flags and selection rules.

Cross-check the binary64 Ritz calculation with an analytic two-term
Jacobi recurrence at 70 decimal digits. Use trace invariance when a
root cluster is indistinguishable at the numerical comparison scale.
Do not change a reported residual sign through clipping.

The numerical comparison tolerances are implementation diagnostics.
They do not bound Monte Carlo error or variational truncation error.

## Additional sampled-weight controls

For each sampled moment, inspect each potentially contributing stratum
and the combined sampled portion with the exact core excluded.

Use absolute peer contributions after proposal weighting. With equal
draw counts, define group masses by summing those contributions and
normalize by their total across the selected sampled strata.

Apply the frozen concentration thresholds to these sampled masses.

- Effective groups at least 32.
- Maximum group share at most 0.10.
- Maximum individual draw share at most 0.02.

Distinguish a structurally absent left column from a potentially
contributing stratum with no observed mass.

A failed sampled-only concentration or support screen is retained as
an unresolved diagnostic for every estimate depending on that moment.
It does not invalidate an otherwise correct implementation audit.

Constant signed-moment deletions require explicit disclosure. A
constant sign ratio alone may follow from a fixed contribution sign
and is recorded separately.

## Combined comparison

Only after both sealed per-job audits pass, bind the decoded summaries
to their audited summary and raw SHA-256 digests. Verify scheduler
identity, source equality and distinct frozen random streams.

Call check_combined(summaries, combined), where the summaries mapping
has exactly dmain and drep and combined is the decoded direct.aggregate
output. Seal this comparison and its verification outcome.

Retain both independent estimates and all failures. A sampled
comparison with zero empirical deletion spread supplies no stochastic
replication evidence. A deterministic core agreement supplies a
reproducibility check only.

## Interpretation

MISSING and UNRESOLVED outcomes must remain visible after authorized
unblinding. Report signed squared residuals even when negative.
Withhold residual norms whenever any required squared estimate is
negative.

A positive ordered scalar Ritz separation alone does not identify
a physical excitation. T1 uses sampled support and the depth-one
scalar vacuum. Depth-one vac, J and phi energies are core-determined.

A passing audit certifies only the checks implemented and completed.
It supplies no independent identification of exact spectral levels,
no rigorous truncation bound and no simultaneous confidence guarantee.
