# Model Contracts and Isolation

Read this reference when selecting, reproducing, or modifying a fuzzy-sphere
Hamiltonian or when an artifact's model identity is uncertain. Do not use it
to infer a new model from a nearby spectrum or a shared symmetry label.

Applies U1 and U2.

## Freeze a model profile

Create one versioned profile before building a basis:

```text
scope_id:
scope_status: contract | calibration | example | historical
model_family:
fermion_or_boson_modes:
flavours_and_physical_meaning:
N_definition:
particle_number_or_filling:
Hilbert_encoding:
Hamiltonian_terms_and_overall_factors:
coupling_names_signs_units_and_tuning_source:
radius_and_operator_normalization:
diagonal_QNs:
off_diagonal_symmetries_and_sector_semantics:
internal_representation_convention:
energy_to_dimension_anchor:
generator_ansatz_and_acceptance_contract:
OPE_operator_component_CG_and_phase_convention:
cache_namespace:
known_representation_or_scale_limit:
```

The profile is an input identity, not descriptive prose. Include it in cache,
result and merge manifests. A model extension gets a new `scope_id` when any
field changes the Hamiltonian, Hilbert space, state labels, normalization, or
observable convention.

Store exact package-facing signs in addition to paper-facing coupling names.
For example, a positive magnitude in a table may be passed as a negative
coefficient to a package term. Test the assembled operator against the stated
formula at a small size.

## Source profiles

These profiles are examples with explicit scope. They are not universal
fuzzy-sphere conventions.

### `dqcp-4f`

```text
scope_status: source-model contract
flavours: 4
filling: Ne = 2*N_orb
Hamiltonian: density plus Sp(2) pairing
tuning: size-dependent DQCP tuning registry
normalization example: current gap mapped to Delta_J = 2
generator: DQCP-specific density-squared/pair-squared ansatz
projected OPE: signed/complex coefficients required
```

The pairing sign and `mom_incr` convention belong to this profile. DQCP
sector routing, OPE prefactors and generator coefficients must not be loaded
from the ordinary O(5) profile.

### `o5-vector-6f`

```text
scope_status: source-model contract
flavours: 6 (five-vector plus one singlet)
filling: Ne = N_orb
Hamiltonian: density - U1*gradient + h1*field in the audited convention
tuning: independent ordinary-O(5) critical-coupling problem
normalization examples: current or stress anchor, recorded separately
generator: density/gradient/field ell=1 candidates in the audited route
cache namespace: ordinary-O(5) only
```

The audited current-normalized Fitzpatrick replay uses seven exact cache
sectors. This is a model/workflow example, not a universal shard count.

For the current six-flavour bitstring ED backend, `6*N_orb <= 63` gives a
model-specific encoding ceiling at N=10. Do not apply that ceiling to
four-flavour DQCP or another representation.

### `ising-selected-source`

Discover flavours, filling, parity, Hamiltonian normalization, operator
component and finite-size protocol from the selected paper or implementation.
Do not invent one universal Ising profile from a quickstart. Use a low-N
example as an API oracle only when its exact source/version is recorded.

## Reproduction contract

Before claiming reproduction:

1. map every paper term to the assembled code term, including factors, radius
   convention and signs;
2. enumerate every sector required for the published observable;
3. record which state fixes the finite-size energy scale;
4. reproduce a small exact or published benchmark without retuning hidden
   parameters;
5. label any target-assisted coupling selection as calibration;
6. verify that the operator/CG/phase convention matches the compared result.

A paper's bootstrap or Monte Carlo dimensions may guide calibration, but they
then cease to be independent predictions.

## Extension change ledger

For a new internal symmetry, representation, flavour count, filling or
interaction, record:

```text
CHANGED_PHYSICS:
UNCHANGED_REGULARIZATION:
NEW_QNS_AND_SECTORS:
REPRESENTATION_TESTS:
NEW_NORMALIZATION:
OLD_ARTIFACTS_REJECTED_OR_MIGRATED:
LOW_N_ORACLE:
RESOURCE_MODEL_RESET:
```

Do not assume old resource fits, state counts, generator coefficients, CG
factors, or finite-size trajectories survive a physical extension.

## Required rejection tests

- A cache from another `scope_id` must fail even when N and dimensions match.
- A coupling sign or Hamiltonian-factor change must change the operator hash.
- A different normalization anchor may reuse raw eigenpairs only if the raw
  Hamiltonian identity matches; it must create a distinct derived result.
- Casimir convention changes must invalidate representation-labelled results.
- A missing tuning source, operator convention or cache namespace leaves the
  artifact diagnostic-only.
