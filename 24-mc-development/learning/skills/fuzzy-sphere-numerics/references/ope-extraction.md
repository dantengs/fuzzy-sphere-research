# OPE Extraction and Projection

Read this reference when computing, projecting, comparing or exporting OPE
matrix elements. Do not use a spectrum row, probability-only mixing table, or
bootstrap-nearest root as an OPE definition.

Applies U1, U3, U5 and U6.

## Declare the observable contract

For each channel record:

```text
scope_id
source_state_or_subspace
target_state_or_subspace
operator_definition_and_spherical_component
source_and_target_sector_QNs
operator_direction_and_red_q
vacuum_or_two_point_normalizer
representation_weight_component
CG_or_Wigner_Eckart_convention
phase_gauge
sphere_to_flat_space_factor
raw_or_projected_status
schema_version_and_source_hashes
```

Do not transfer prefactors between models. Numerical factors such as square
roots of representation dimensions are meaningful only with an independently
tested component and CG convention.

## Apply rectangular operators explicitly

For an operator from source basis to target basis:

```julia
image = operator_source_to_target * Vector(source_state)
amplitude = target_state' * image
```

Verify the reverse/adjoint channel when available. Test forbidden matrix
elements implied by exact QNs and at least two representation components when
checking a reduced OPE.

Form ratios only after the numerator and denominator use compatible state,
operator and normalization conventions. State which microscopic normalization
cancels and which group-theory factors remain.

## Preserve complex projected states

If

[
|P_a\rangle=\sum_i c_{ia}|E_i\rangle,
]

persist the complex (c_{ia}), raw-state order/IDs, basis hashes, phase rule
and coefficient Gram matrix. (|c_{ia}|^2) alone loses signs, phases and
unitary rotations and cannot reconstruct
(\langle P_a|O|P_b\rangle).

Validate:

- projected-state norms and mutual overlaps;
- coefficient unitarity/isometry in the selected subspace;
- direct-vector contraction versus coefficient-transformed raw matrix;
- forward/backward conjugacy;
- invariance under rephasing raw eigenvectors;
- K2 subspace residual and source/target closure;
- state and operator hashes on both sides.

If the persistent artifact lacks complex coefficients, treat it as
classification-only evidence and recompute the projected contraction.

## Keep raw and projected objects distinct

A raw energy eigenstate and a K-projected subspace mode need not be the same
operator. Export separate IDs and fields:

```text
raw_state_id
projected_mode_id
projection_subspace_id
raw_amplitude
projected_amplitude
projected_energy_expectation
projected_energy_variance
dominant_raw_weight
subspace_amplitude_norm
```

For near-degenerate raw candidates, the invariant diagnostic is often the norm
of the OPE vector over the candidate subspace. Do not select one arbitrary raw
column because its phase or amplitude looks more convenient.

If projection is one-dimensional and an OPE is unchanged, report it as a
regression check, not as evidence that the spectrum or operator improved.

## Gate projected-OPE publication

Publish a projected OPE dataset only when one PASS manifest binds all five
classes of evidence:

1. the exact model, Hamiltonian, normalization, component, CG and phase
   contract;
2. immutable source/target eigencache identities and a publication boundary
   that does not split a required multiplet;
3. an accepted generator plus raw-K2 Hermiticity, negativity, closure,
   threshold-gap and cutoff-stability gates;
4. complex projection coefficients, raw-state order/hashes and agreement of
   direct-vector with coefficient-transformed contractions;
5. independent validation followed by create-only atomic publication of the
   exact declared artifact set.

Failure of any class leaves the result diagnostic at its justified evidence
tier; it must not be promoted because the other four classes pass.

## Prevent unsupported channels

Check the representation product and operator quantum numbers before
constructing a channel. The presence of a higher state in the spectrum does
not imply that it appears in the chosen OPE. If an operator basis mixes the
desired structure with allowed contaminants, enlarge the independent probe
basis and solve the mixing problem; until then label the result a diagnostic
combination, not the target OPE or a bound.

## Compare with external conventions

Scaling dimensions with matching quantum numbers can be compared directly
after scale conventions are aligned. Individual fuzzy-sphere OPE coefficients
cannot be equated to bootstrap effective/mixed coefficients until two-point
normalization, representation/CG convention, phases, component multiplicity
and the mixing map are explicit.

Preserve all compatible bootstrap roots as many-to-many diagnostic edges.
Never use the nearest root to assign operator identity or discard weak-OPE
roots.

## Required tests

- Randomly rephase every input state and preserve physical ratios/invariant
  loops.
- Randomly rotate a degenerate raw subspace and preserve projected results.
- Reject an `abs2`-only artifact for projected OPE reconstruction.
- Compare direct-vector and coefficient-transformed contractions.
- Verify adjoint/conjugacy and forbidden sector transitions.
- Check model-specific CG factors with multiple components or exact tensors.
- Require `schema_version`, conventions and hashes in every published OPE
  table.
