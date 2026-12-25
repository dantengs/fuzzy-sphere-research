# Independent engineering review

2026-12-21 UTC. The review began in a clean context. Inputs were limited to
the computing and blinding rules, result-free contracts, plans, source and
tests. The reviewer did not consult empirical outputs, histories or solver
logs. Only ROOT may authorize a particular sealed cluster operation.

## Scope

The original reference is the LF snapshot at
`b4512513e3816ed1af1f253fc01e4a49e5cc3602`. The three SHA-256 values in
`../validation/driver.py` were checked against the original source files
before editing. The only real inputs in scope are the unchanged pilot for
the two scalar trials and, after independent review and separate approval,
the unchanged vector pilot. Every execution is a deterministic replay for
engineering purposes. The same seed does not produce an additional
independent sample. No pooling, altered windows, stage progression, exact
reference calculations or scientific conclusions are part of this review.

## Review sequence

1. Lock the source, effective settings, resources and attempt identity.
   Check the pinned runtime and library versions, single-thread settings,
   processor affinity, fresh private paths and captures for both output
   streams. Keep every attempt, including a failed precheck.
2. The optional original-Python diagnostic profile is permitted only under
   its own protocol. The profiler wraps nested functions. Its inclusive
   timings overlap, so it cannot serve as the baseline for speedup.
3. Compile the candidate with strict binary64 operations. Require independent
   code review and the sealed synthetic prechecks below before any candidate
   pilot. Confirm that native execution cannot fall back silently and that
   the explicit Python reference works independently of the extension.
4. Compare the scalar pilot in fresh, isolated processes on the same core,
   preserving every raw record and summary. Require the untouched baseline,
   active native implementation, identical timing boundaries, independent
   random-stream and normalization checks, byte equality and complete
   provenance. Inspect only allowlisted engineering receipts after sealing.
   Keep acceptance evidence separate from timings.
5. Review the scalar gate before a separate authorization of the vector
   pilot under the same controls. Stop on missing evidence or failure.
   Diagnose using the smallest relevant synthetic case. Keep all versions
   and attempts. No automatic retry, new stream or extension of a stage.

## What the checks establish

- `test_boundary.py` incorporates the signed Fock-space construction in
  `test_series.py`. `test_vector.py` independently checks the vector basis,
  exchange phases, trial signs, interaction and closure. The two suites
  exercise rational block norms, immediate predecessor failure for the rate,
  midpoint relations, and full Hamiltonian insertion including the final
  coordinate. The adjacent-order identity holds after averaging all labels.
  It is not an identity for one draw.
- The original scripted tests cover generator ordering, discards, raw
  records and restoration. Scalar scripted sampling covers the pilot.
  Vector scripted sampling covers all named settings without using random
  numbers. Their approximate floating-point comparisons alone do not
  establish exact replay. Original failure-injection tests patch Python
  functions and must explicitly select the Python reference.
- `test_native_edges.py` uses only constructed arrays and scripted objects,
  with no production random generators. It exercises bitwise recurrence
  agreement, byte order, unaligned read-only buffers, invalid labels and
  orders, signed zero, overflow, two ways to lose a small contribution,
  partial failed records and interrupted writes.
- Machine validation of an independently sealed full replay is still
  required. A matching pilot checks software equivalence on those inputs.
  It does not establish statistical precision or performance at other sizes.

## Source decisions

The optional original boundary pilot profiler passed static review under
these paired SHA-256 digests.

| File | SHA-256 |
| --- | --- |
| `../validation/PROFILE.md` | `b030a494ba6b1e3b61a788c471c2d3cd820ab5997152da6ccb0c35b8d26f2c02` |
| `../validation/driver.py` | `df4276a8f4b0cba7e71d3dcd0cf4ea8e406160d459ed3be9705dd70a16913d81` |

The profile driver records affinity. The external launch must also verify
single-core binding, SciPy version and scheduler completion. Preserve the
exact driver for subsequent receipt validation.

On Windows, exporting just a subtree can omit the repository-root Git
attributes and alter line endings. Verify the three original LF digests
before queueing. A transport correction after a snapshot rejection requires
a fresh recorded attempt with an unchanged source lock.

The following implementation passed static inspection for the synthetic
gate. Selection occurs before output creation. The standard entrypoints
retain their signatures and restore the absolute moments in Python.
Removing only the selector and preflight additions and reinserting each
Python helper body at its original indentation reproduces both original
source digests exactly. The dependency `series.py` also remains unchanged.
The extension calls the supplied generator, copies validated native-endian
buffers, preserves binary64 product and addition order, and checks floating
exceptions. A group contains at most two terms, so addition from positive
zero also reproduces the sign of a zero `math.fsum`. Malformed integer
orders retain the scalar half sums. Vector half sums remain null on that
path because its validation precedes summation.

| File | SHA-256 |
| --- | --- |
| `../../boundary.py` | `f687e838068f8a13d17d4e095aeb25e9de8ee9cadfb29d6ee805879135c88e42` |
| `../../vector.py` | `81d1c9c3a4eb6e938cfa126d1463b3498542540781e368b0a9500eb26266ce4b` |
| `../module.cpp` | `db3616d0ee2f76afb8dc7f3f1d095a41559ab2e286180115d6574f4800ddceee` |
| `../kernel.hpp` | `2878af29c8079074af3fbb16a7fa05da3e1c2bbd66fa83c86b7fd050ae8893e1` |
| `../Makefile` | `a1e6d4ad891a0ff2f30cfd2688cfedec86647ee95607fd9a736b5536e57fd84a` |
| `../__init__.py` | `881a2d244e436950b46996c55938166f42bbbd2ea453303674e5e51e240c2254` |
| `test_native_edges.py` | `0e21419dc9df3ba58e4484954a4f81e8edc7313df0d96c02b1565cd16a0e8503` |

The tables bind reviewed source only. Compilation, runtime checks and
performance require their own sealed evidence.

## Validation harness

The following snapshot, together with the pinned driver and synthetic
edges above, passed static review. The controller launches fresh workers
in separate directories and seals each worker before comparison. The
precheck checks signed physics, selector rejection, corrupted synthetic
records and exact failure evidence. Replay checks byte equality against
the original and separately reconstructs the stream, propagation and
summary using an explicit scalar recurrence. The native invocation probe
requires a real built-in function and a completed call for every trial.

| File | SHA-256 |
| --- | --- |
| `../validation/PROTOCOL.md` | `ac0d3262ef4bb9a54206e1c05666cf06477a3913e187085730d76567ca06218d` |
| `../validation/pair.py` | `eeb1744609f3314e49e845cae5b433a5e515e8a0d01c7a8f36c5b99839772f3e` |
| `../validation/worker.py` | `05f1ba4445e21ce0f1862c8e9ded05364c46df8deeebfc44f98f63f5b1ac7dc2` |
| `../validation/audit.py` | `f3d2df91cd8300a3f2c2763194a4955efcbbd5912586712f581dc9f6c4fe2765` |

Only the separate timing gate may publish comparative timings. The four
fixed pairs alternate execution order. Report the median and range of
matched process-time ratios, then the same quantities for the draw loop.
Process time includes imports, probes and teardown. The draw loop includes
NumPy calls and serialization and excludes file opening and final close.
Flag sensitivity to order or a range spanning unity. The measurements
support claims only for these inputs and resources. See
[`PROTOCOL.md`](../validation/PROTOCOL.md) for the exact release conditions.
