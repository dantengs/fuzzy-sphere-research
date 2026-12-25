# State Identification and Spectral Windows

Read this reference when labelling eigenpairs, resolving degeneracies,
normalizing energies, comparing runs, choosing a saved energy window, or
tracking states across N. Do not use energy order or bootstrap proximity as a
standalone operator classifier.

Applies U3, U4 and U9.

## Refine exact degeneracies

Partition returned states into verified energy-degenerate blocks using a
declared absolute/relative tolerance tied to solver accuracy. Do not build
large blocks by transitive chaining across merely small adjacent gaps.

Within each energy block:

1. perform full-rank SVD or Löwdin orthogonalization;
2. diagonalize the projected L2;
3. split by the resulting L2 eigenvalues;
4. diagonalize the projected internal Casimir/commuting labels in each
   remaining block;
5. fix only the phases needed for deterministic output;
6. recompute Rayleigh energies, H residuals, symmetry residuals, norms and
   the Gram matrix.

Fail closed if the block loses rank, residuals exceed their declared limits,
or large overlaps connect states assigned to different energy blocks.

Casimir is representation evidence, not always a unique representation ID.
Store its convention, value and residual together with highest-weight/Dynkin
labels when available, discrete QNs, multiplicity/copy identity, and any
ambiguity.

## Treat the cutoff boundary as a physical gate

Track at least:

```text
requested_count
oversolved_count
published_count
energy_window
last_published_energy
first_discarded_energy
boundary_gap
boundary_block_or_multiplet_status
```

Before truncating an oversolved eigensystem, determine whether the last
published and first discarded states belong to the same exact/near-degenerate
block or required symmetry multiplet. If they do, increase the publish count
or reject the artifact. Oversolving 96 states and taking the first 72 without
testing 72/73 is not a boundary proof.

Also distinguish finite-window closure from boundary closure: a saved sector
may extend above the requested analysis energy yet still cut a multiplet at
its last row.

## Compare invariant objects

Across solvers, seeds, thread counts or cache replays, compare:

- sorted/unordered low-energy sets within a declared window;
- projectors and principal angles for degenerate/mixed subspaces;
- Gram matrices and symmetry spectra;
- traces/norms of operator blocks;
- OPE subspace norms or phase-invariant loops;
- sorted K2 spectra and selected low-K2 projectors.

Do not require columnwise vector equality at a cutoff boundary. Independent
ARPACK calls may choose different bases or different boundary vectors without
changing the stable low-energy subspace.

## Normalize finite-size energies

Use one declared energy-to-dimension map. Common protected anchors are

[
alpha_T=\frac{3}{E_T-E_0},\qquad
alpha_J=\frac{2}{E_J-E_0}.
]

A multi-level fitted scale is allowed, but then the protected levels used in
that fit are calibration inputs rather than exact predictions. Output every
candidate scale separately and state which one generated each dimension.
Spectrum, generator, K2 and OPE data within one point must share the same raw
Hamiltonian and declared scale.

## Identify finite-size primaries conservatively

Use labels that describe evidence:

- `K_primary_subspace_supported`;
- `K_descendant_dominated`;
- `K_mixed_or_threshold_indeterminate`;
- `K_cutoff_sensitive_indeterminate`;
- `unclassified_or_unreachable`.

A low K2 mode is a finite-size subspace candidate, not an exact CFT primary.
For a projected state, report its H expectation and energy variance; do not
replace it with the nearest raw eigenvalue.

## Track across N

Start with exact `(scope_id, representation, spin, parity, other QNs)`.
Within a matching sector:

1. preserve all plausible one-to-many branches near crossings;
2. use wavefunction overlap only when bases admit a justified map;
3. otherwise build fingerprints from operator matrix elements, subspace
   projectors or invariant response vectors;
4. record the matching rule and confidence;
5. keep energy ordinal as `ordinal_provisional`.

Never choose a branch because it improves a continuum fit or approaches a
bootstrap root. Unresolved levels belong in a disposition ledger rather than
being silently dropped.

## Required tests

- Repeat a degenerate solve with different initial vectors and recover the
  same refined subspace labels and invariants.
- Apply a random unitary rotation within a degenerate block and preserve all
  physical comparisons.
- Force a retained/discarded degeneracy and require publication to fail.
- Include two operator copies with the same energy/QNs and verify multiplicity
  is not deduplicated away.
- Verify that changing the normalization anchor changes derived dimensions
  without changing raw eigenpair identity.
