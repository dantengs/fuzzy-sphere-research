# blindpd v0.5.4 implementation correction

This is a versioned derivative of frozen `analysis/hardgate_v052`, itself derived from v0.5.1. The original directory,
its freezes, protocols and configurations remain unchanged. No comparison directory
or unblinding code is included. Freeze this derivative before any run on computed data.

The physical rules, SO(5) sectors, primary threshold, raw-class weight, descendant-span
options A/B, truncation levels, normalization and OPE routes are inherited unchanged.
The corrections are fixed by synthetic implementation counterexamples:

1. Between distinct eigensolves, an expanded-window state maps to a block state only
   when its energy, C2, X and P identify a unique one-to-one match at the existing
   tolerances. Exact shared-eigensolve column mappings retain their recorded indices.
2. An unresolved eigenvector phase cannot be replaced by +1 in a coherent coordinate
   map. Any active row with an unresolved phase raises an explicit error. Exact-zero
   rows remain zero. This may stop an analysis whose saved inputs lack the needed phase
   evidence; it does not fabricate a family classification.
3. A failed requested shrink variant is recorded for every affected raw state and mode.
   The stability status is `window_incomplete` unless an available variant already
   demonstrates instability. It propagates to the existing uncertain-window category.
   A legitimately absent sector/outside-domain state remains distinct from a failed run.
4. Tracking applies the unchanged max_jump gate before assignment. Among allowed
   matches it maximizes matched cardinality, then minimizes total prediction error.
   Ambiguity uses the same constrained full-assignment problem and unchanged margin.

No choices above depend on a published primary/descendant answer or on the outcome of
rerunning computed spectra. Synthetic tests cover opposite-X/P degeneracy, ambiguous
mapping, unknown-phase compositions, one/all failed variants and assignment cases
where post-filtering the unconstrained optimum drops a feasible match.

The new freeze and code manifest identify this implementation. A rerun can be compared
to v0.5.1 to describe the consequences, without modifying either frozen result.

## v0.5.4: anchored same-L phase propagation

The frozen v0.5.2 replay stopped at N11 (0,0), L2, target/block row 68.
The already-recorded L2-to-L2 reciprocal links to independently anchored
rows 28 and 32 have amplitudes about 2.10 and 1.96 and establish the same
positive relative phase. L1/L3 links do not meet the unchanged 1e-6 gate.

Use same-L Hermitian conjugacy, whose angular normalization factor is exactly
1 in the existing formula. Only anchors in the same C2 (existing 1e-5
tolerance), same X, and opposite P are eligible. Opposite P at fixed L is
the existing one-step family parity rule (-1)^(L+1+L). Numerical leakage
into a forbidden channel is never coordinate-identity evidence. Require
both reciprocal amplitudes >= 1e-6 and all allowed anchors to agree in sign.
Propagate only from known phases, repeat to closure, and leave wholly
unanchored components unresolved. Coherent use still fails explicitly.

Exploratory provenance: the attempted v0.5.3 freeze used a wrong relative
working directory, and its shell continued into an unfrozen replay. That
trial stopped at N11 L3 row 46: all allowed singlet anchors gave sign -1,
but a forbidden C2=5, same-P leakage of 1.043e-6 gave the opposite sign.
The trial is retained as exploratory and failed, not claimed as frozen or
accepted. v0.5.4 implements the physical selection above, with synthetic
checks for contradictory allowed anchors, wholly unanchored components,
weak amplitudes, and forbidden leakage. This snapshot is frozen before
its own data replay. No sign is selected to match an old classification.

Physical A/B descendant semantics, thresholds, OPE routes and normalization
are unchanged. The earlier failures are not retrospectively relabeled passes.
