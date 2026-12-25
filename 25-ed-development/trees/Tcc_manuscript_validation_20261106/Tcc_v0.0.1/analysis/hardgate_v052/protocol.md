# blindpd v0.5.2 implementation correction

This is a versioned derivative of `analysis/hardgate` v0.5.1. The original directory,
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
