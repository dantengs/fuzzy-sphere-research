# Conformal-Generator and K-Dagger-K Projection

Read this reference when fitting a microscopic approximation to
`P+K`, constructing K-dagger-K, or classifying finite-size
primary/descendant subspaces. Do not use it to change the Hamiltonian spectrum
or to infer states outside the computed source/target windows.

Applies U3, U4 and U5.

## State what the generator can do

A fitted generator rotates or selects within an already computed low-energy
space. It does not change H eigenvalues, supply missing intermediate states,
or prove that the microscopic point is an exact CFT.

Define, with model scope:

- the microscopic candidate operators and spherical component;
- source, target and anchor sectors;
- training constraints and phase convention;
- calibration amplitude;
- holdout irreps/channels;
- rank, singular values, condition, residual and leakage limits;
- the exact rule for choosing raw, fitted or rejected output.

Candidate operators and constraint counts are model-specific. Do not copy the
ordinary O(5) three-candidate fit into DQCP, or vice versa.

## Separate source, target, anchor and publish cutoffs

- source cutoff: states to classify or mix;
- target cutoff: intermediate states used by K actions;
- anchor cutoff: states needed to bracket generator constraints;
- oversolve/publish cutoff: protects eigensystem boundaries;
- analysis window: states eligible for claims.

Vary them independently. Require the target ceiling above every source energy
used in the projection, with a recorded closure margin. Require anchors on the
needed side(s) of every fitted target. A full-rank fit without an anchor
bracket remains rejected.

## Generator acceptance

At minimum validate:

1. microscopic candidates reproduce their intended integrated Hamiltonian
   terms or normalization identities;
2. the constraint/Gram system has the required numerical rank;
3. condition and residual pass declared absolute gates;
4. phase/imaginary leakage is compatible with the model convention;
5. vacuum leakage improves or stays within the non-regression contract;
6. held-out action norms, amplitudes, fidelities and conjugacy pass;
7. all source/target/anchor and publish-boundary checks pass.

A diagnostic route may run a clearly labelled raw generator after a fit is
rejected. Production projected OPE and publication must still require the
declared accepted-generator contract.

## Construct the lowering map

In an energy eigenbasis, select lowering matrix elements without pre-labelling
the target as primary:

[
\langle j|K_0|i\rangle =
\begin{cases}
\langle j|\Lambda_0|i\rangle,& E_j<E_i,\\
0,& E_j\ge E_i.
\end{cases}
]

For a scalar source and the audited rotational convention,
(K^\dagger K=3K_0^\dagger K_0). For spin (ell>0), include the
Wigner--Eckart channel weights:

[
w_{\ell,\ell+1}=\frac{2\ell+3}{\ell+1},\qquad
w_{\ell,\ell-1}=\frac{2\ell-1}{\ell}.
]

Use this formula only when the chosen (m=0,q=0) component and rotational
normalization satisfy its assumptions. Test another component or an exact CG
identity where possible.

## Validate K2 before diagonalization

Construct the raw K2 block, then:

1. measure Hermiticity error;
2. reject material negative eigenvalues using a tolerance tied to numerical
   error;
3. only after those gates, use a Hermitian view/symmetrization for stable
   diagonalization;
4. never clamp negative values to zero to manufacture a valid spectrum.

Persist the complete low K2 spectrum, eigenvectors/coefficients, source order,
threshold counts and gaps. Check that projector weights are monotone as the
threshold increases.

## Threshold and cutoff audit

A threshold is meaningful only when a stable spectral gap separates kept and
discarded modes. Report:

- K2 eigenvalues around the threshold;
- kept/discarded gap;
- selected dimension at several thresholds;
- source/target/anchor closure;
- a larger-cutoff comparison of the low-K projector;
- H expectation and variance in each selected mode.

If a classification changes with cutoff or threshold, label it mixed or
cutoff-sensitive. Do not tune the threshold to obtain the expected number of
primaries.

## Model examples

`dqcp-4f`: the audited canonical generator uses density-squared and
Sp(2)-pair-squared candidates; an optional gradient is sensitivity-only.
Sector routing preserves the declared SO(5)/particle-hole/flavour labels and
uses model-specific (R_y) behavior.

`o5-vector-6f`: the audited route uses density, gradient and field
(ell=1,m=0) candidates with distinct source/target/anchor sectors. Its
three constraints and seven current-normalized cache sectors are scoped
examples, not universal requirements.

## Required tests

- Reject rank-deficient or ill-conditioned fits and missing anchor brackets.
- Reject non-Hermitian or materially negative K2 before clipping.
- Reproduce the scalar factor 3 and non-scalar Wigner--Eckart weights.
- Rotate a degenerate K2 subspace unitarily and preserve its projector.
- Increase each cutoff separately and identify which closure condition moved.
- Require an explicit publish-boundary check for every source/target cache.
