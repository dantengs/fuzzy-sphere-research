# Blind mathematical controls for the N=12 pilot

## Execution contract

Use the frozen validator snapshot with Python 3.9.25, NumPy 2.0.2,
SciPy 1.13.1, Numba 0.60.0, the mechanical popcount compatibility
edit and the portable native stub.

The dispatcher sets one thread before import and isolates streams,
caches, inputs, outputs and failed attempts. Allocate one job per
label, at most 4 GiB and 20 minutes. These limits are unmeasured
design budgets.

Call control.run(label, out) in an empty existing directory.
The validator is excluded from the sampler snapshot.

| Labels | Scope |
|---|---|
| cs3, cs4, cs5 | Full small-system symmetry and rotation controls |
| cs12 | Polynomial representation identities and occupation probes |
| cb3, cb4, cb5, cb12 | Independent determinant boundary controls |
| cl12 | Independent Gaussian single-layer construction |

PCG64DXSM seeds are 4132120000 + 100 times the family index + N,
with s=1, b=2 and l=3. Any randomness used internally by sparse
norm estimation is separately initialized to the job seed.

No simulation measurements or historical numerical inputs enter
the controls.

## Sector construction

The channel order is vac, J, phi, T.

| Channel | ell | C2 | Physical parity |
|---|---:|---:|---:|
| vac | 0 | 0 | +1 |
| J | 1 | 3 | +1 |
| phi | 0 | 2 | -1 |
| T | 2 | 0 | +1 |

Compare states.Local.power(bits,0) with independent S4 moments.

For t=(1+x)/2 the density is 6t(1-t). Conditional on t the squared
fraction of the first complex coordinate is uniform. Both phases
must cancel. Gauss-Legendre polynomial integration gives A and its
first x moment. Multiplication of the latter by 2(N+4) gives phi
by the beta integral.

Construct J from occupied orbital and spin labels. Construct contact
CG tensors by lowering the highest-weight state and compare both
stored singlet mode tables.

For T the commutator

    [P_t,P_t^dagger] = 2 - sum_i CG(i,t-i)^2 n_i

annihilates every two-per-orbital shell configuration. Consequently
the anticommutator on A reduces to 2 P_t^dagger P_t. Remove pairs
using positions in ordered occupation lists and restore only the two
missing shell slots.

For N=3,4,5 use the small reference for neutral bases, one-body lifts
and symmetry matrices. No Hamiltonian diagonalization is performed.

The raw vacuum phase is positive in the neutral M=0 convention.
The up and even occupation counts cancel the fermion and flavor
signs. The orbital phase is even. Raw parity therefore acts by
complementing the reversed bitstring. Physical parity additionally
multiplies by (-1)^ell.

The small-system controls test full normalized seed residuals and an
M=0 mixture of vac and J with nonzero angular-momentum residual.

Apply the actual finite rotation

    exp(-i alpha Lz) exp(-i beta Ly)

in the full neutral space. Compare all magnetic components with
the signed Wigner law through rank two. The fixed angle pairs in
radians are (0.41,0.73) and (-0.56,1.93).

At every size check the ten symplectic generators, their trace
normalization, commutator Casimirs, a finite rotation of the
five-vector and its wedge coefficients.

Averaging this wedge makes A internally invariant. A filled pair of
flavor frames transforms by det(R)^2=1 under orbital rotations.
Check the finite rotation intertwiner of the pair embedding and
the rotated dipole and quadrupole, including their particle-hole
images.

At N=12 compare 17 fixed occupation probes and their parity partners,
including four configurations with displaced pairs.

The N=12 controls do not enumerate the many-body space. They do not
exhaustively certify all local rows or higher Krylov powers.

## Boundary estimator

Compare fields.response with a full four-flavor Slater construction.

Orbital index is outermost, followed by spin and valley. Both spins
see the same complex u. Use bra flavors 0,3 and ket columns
(c,s,0,0) and (0,0,s,c).

Each current summand is the sum of determinants with one bra row
and one ket column replaced, including the double insertion at their
intersection. Use m times each Pauli product with trace square four.
The Casimir convention divides these generators by sqrt(8).

Save the individual terms in node, sign, fixture, component order.
The sign order is negative then positive. The components are vacuum
followed by the ten generators.

Fixtures are the identity, directed shear, asymmetric complex matrix
and indefinite-metric-preserving matrix.

Compare before averaging the signs. Integrate vacuum, summed current
divided by ten, and x times vacuum against 3(1-x^2)/4.

After sign averaging the polynomial degree including the measure
is at most N+3. The independent Gauss-Legendre rule covers that
degree.

Divide by the identity integral and det(u). Compare fields.weights.
Check orbital reversal, meridian flip, complex scalar multiplication,
the analytic identity profiles and the centered north guide.

The x projection uses relative orientation after the internal symmetry
reduction. A fixed auxiliary-field realization need not itself be
SO(5) invariant.

## Gaussian layer

The cl12 control uses an independently constructed Legendre grid,
binomial orbital projectors, the full four-index contact tensor and
dense 24 by 24 matrix exponentials for individual factors.

Compare both portable backends at dt=0.02 and dt=0.04 using one
Gaussian array, one isolated Y factor and one asymmetric sparse
array per step size.

The reflected flattened index determines the reverse sweep. The
determinant is independently compared with the exponential of the
accumulated trace. Check the indefinite metric and centered north
guide as additional invariants.

These are single-layer and boundary checks. They do not bound
finite-step, population, projection or statistical errors.

## Acceptance and evidence

Each NAME_lhs in raw.npz is paired with NAME_rhs. All arrays must
be numeric, nonempty and finite. Paired shapes must match.

The acceptance statistic is

    max(abs(lhs-rhs)/(1+abs(rhs)))

The predeclared tolerances are

| Check | Tolerance |
|---|---:|
| Direct seed amplitudes and parity probes | 2e-12 |
| Other floating-point comparisons | 1e-10 |
| Integer labels, layout and charges | Exact |
| Small-system normalized column residuals | 1e-10 |

The tighter tolerance applies to short polynomial sums. Matrix
exponentials, products and finite rotations receive a wider rounding
allowance. These are numerical acceptance tolerances without a
rigorous floating-point error bound.

Require all small-system seed norms and N=12 channel probe maxima
above 1e-9. Require the displaced T probe maximum above 1e-9 and
the signed shear response difference above 1e-5. These guards
prevent vacuous passes.

audit.json records individual errors, tolerances and verdicts.
Numerical invariant failures raise after both files are saved.
Unexpected exceptions retain partial evidence and an incomplete
verdict when writing remains possible.

Treat missing evidence as unverified. Preserve failed attempts.
Do not replace seeds or loosen acceptance gates based on outcomes.

## Independent review

A separate reviewer should inspect both mathematical constructions
and reconstruct the comparisons from the numeric raw arrays inside
the authorized isolated environment.

control.replay(label,out) additionally regenerates the evidence,
requires identical keys, dtypes and values, independently applies
allclose to the raw operands and verifies audit.json.

Exact replay assumes the same software, hardware and numerical
library environment. Cross-platform bitwise reproducibility has
not been established.

Replay supplements independent source and raw outcome review.
No simulation signal, detection, non-detection or physical spectrum
is inferred by these controls.

## Completion of the missing control functions

The coupling is g=1. The sector probes are deterministic, with their
exact masks specified in _probes. No probe selection consumes RNG.

The four displaced probes remove flavors 0 and 3 and insert flavors
1 and 2 at different orbitals with equal pair orbital sums.

The finite particle-hole checks include the rotated current and
quadrupole kernels. The particle-hole transformation is unitary.
Index exchange uses transpose without complex conjugation.

The boundary control uses a directed shear of 0.1 at entry (0,1).
Its nonzero guard applies to the maximum absolute difference between
the two signed vacuum responses over the independent Legendre grid.

The complex asymmetric and metric-preserving fixtures use independent
consecutive Gaussian draws from the prescribed generator. Their
Frobenius perturbation and generator scales are 0.09 and 0.12.

Each time step uses one fresh Gaussian field array. The isolated Y
and asymmetric sparse fixtures are deterministic as specified in
_layer. Both backends receive copies of the same three input rows.

The layer reference omits exactly zero generator factors. All other
factors use dense matrix exponentials in written product order.

The original evidence format, failure handling, tolerances and
independent audit requirements remain unchanged.
