## Blind confirmation and pre-test review

No prior MC or ED physical results, hints, or session outcomes were
present in my starting context. I inspected only permitted source and
protocol materials. No results, simulations, tests, file writes,
network access, Git history or subagents were used.

Git metadata commands were unavailable. Branch and minimum revision
verification therefore rely on the dispatcher's stated verification.

## Scientific findings

No critical cheating mechanism, spectrum input, adaptive selection,
or evident sign or normalization defect was identified by static review.

The implementation uses a centered charge determinant, paired
whole-group deletions, pre-resampling endpoint measurements and the
declared four independent streams. The J response is consistent with
the four nonvanishing generator insertions at the north bra. The
seven Jacobi nodes cover the required angular polynomial degree.

Important limitations and integrity gaps remain.

- af.py checks four thread variables. The protocol specifies seven.
  The verifier requires all seven, although the job summary alone
  cannot establish their original values.
- The configuration's source tag 4ecd75f does not authenticate the
  complete N12 implementation. The dispatcher must independently pin
  the precise solver, dependencies, protocol and verifier bytes.
- af.aggregate reads raw archives without authenticating their
  summaries or seals. Require individually successful audits before
  aggregation. check_combined independently verifies both archives
  and summaries again.
- The determinant and metric gates do not establish accurate
  projected signs, adequate independent ancestry or reliable rare-tail
  coverage. The reported Student intervals remain approximations.
- A resolved primary slope is a finite-time trial-state observable.
  It cannot establish a spectral gap, plateau, rotational convergence
  or continuum limit. Preserve every signed estimate and exclusion.

## Frozen verification and invocation

Save the Python block as experiments/so3_mc/n12/af_verify.py.
Freeze it with the reviewed af.json and isolated dependencies.
Use the prescribed Python and library versions, single-thread
environment, native stub and masked sealed worker.

For each authenticated job separately, invoke
`af_verify.run(label, source, out)`.

The source directory contains raw.npz and summary.json. Supply a
different empty private output directory for each audit. Seal
audit.json even on failure. Never expose its contents or exceptions.

The verifier reproduces every group using independently implemented
SMC orchestration and the frozen fields.weights and Numba layer.
It checks group zero's first walker using unfused dense Pauli products
and independent 48-mode determinant minors with Legendre integration.
It also verifies analytic zero-time normalization and explicitly
omits each group when checking the jackknife construction.

All numerical tolerances are fixed in TOLERANCES before testing.
Raw replay requires exact bytes. Scientific flags and non-detections
are accepted when correctly reported.

After all four successful authenticated audits, construct
`paths = {k: directory / "raw.npz" for k, directory in inputs.items()}`,
obtain `result = af.aggregate(paths)`, then invoke
`af_verify.check_combined(inputs, result)` inside the sealed worker.
Success returns None. Any inconsistency raises a generic exception.
The dispatcher must retain the authenticated input-to-audit binding.

The replay shares the frozen propagation and projected-weight kernels.
The independent dense checks cover predetermined samples and do not
constitute independent evaluation of every walker or a proof of the
physical model.

尚未进行真实数据核验。Source review only. Syntax, runtime, actual
archives and numerical agreement remain unverified. A fresh clean
independent context must conduct the post-test review after every
real test, without inherited outcomes or hints.
