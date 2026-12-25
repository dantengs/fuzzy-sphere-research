# Compiled Ising measurement backend v1

Frozen engineering scope, 2026-12-21 UTC. Physics source base
`b4512513e3816ed1af1f253fc01e4a49e5cc3602`. This plan grants no permission
to run, advance stages, inspect results or change earlier judgments.

## Contract

Replace the measurement loop of `boundary.py` and `vector.py` with C++17.
Preserve the scalar and vector contracts and plans, the fixed configurations
and seeds, trial construction, exact rate certificate, prefactor, retained
sums and summary. Leave the separate `series.py` algorithm unchanged.
The explicit reference backend keeps the original Python loop.

One fresh NumPy PCG64 generator per trial. For every index including discard,
the C++ loop calls the same bound NumPy Poisson and integer methods once in
that order. Preserve the complete layer vector, both half sums and one sampled
label. Apply the dense recurrence from the initial trial for every realized
order in ascending coordinate order. No truncation, replacement, label
averaging, fitted correction, extra generator or adaptive scheduling.

Use binary64 with round-to-nearest, no reassociation or fused multiply-add.
One- and two-term group sums are correctly rounded by adding their rounded
products from positive zero, equivalent to `math.fsum` for these groups.
Keep the last insertion component even though its trial component is zero.
Preserve Python's finite-float representation, JSON punctuation, record
order, exclusive output creation, null moments on failed measurements and
stop-on-error behavior. Never switch automatically to another backend.

## Verification boundary

Before any authorized physical execution, require independent source review
and synthetic tests of both sectors. Check order zero and positive orders,
every label, malformed inputs, arithmetic failures, partial records, stage
restrictions, generator order including discards, normalization and exact
JSON bytes against the isolated original. Use independent validation for
the physical formulas and numerical checks. Record source, compiler, flags,
binary, interpreter, NumPy, selected backend and resource identity externally
so the scientific output schema remains unchanged.

Only ROOT controls sealed execution and versions the validation and timing
protocol separately. Compare full entrypoint and trial sampling time with the
same work and pinned single-thread environment. Report kernel scope separately
if measured. Retain failures, avoid extra physical measurements and never
progress automatically. This optimization alone cannot establish statistical
precision, projection adequacy or physical conclusions.
