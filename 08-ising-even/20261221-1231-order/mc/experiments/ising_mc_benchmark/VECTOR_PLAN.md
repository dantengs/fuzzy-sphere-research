# vector-v1 | Blind vector-sector Poisson projector

Prospective source draft pending independent mathematical and implementation
approval. No execution, stage transition or release authority.

## 1. Scope and immutable dependencies

Bind VECTOR_SCOPE.md, VECTOR_CONTRACT.md, ONEGAP_CONTRACT.md and
VECTOR_STAT.md. Preserve the applicable safeguards of BOUNDARY_PLAN.md
and SERIES_STAT.md.

MC base a8d64d40633395c92c1ddf7126e63dffc735c584.
Independent ED base 4b38d211788554bb598158ecfc089fcd439865bc.

Add vector.py independently. Keep series.py and boundary.py unchanged.
Reuse series constants, propagation and JSON encoding, and boundary.positive.
The vector interaction, folded model, three-dimensional rate construction
and paired measurement are sector-specific.

Use only N=Ne=5, h=3.160, V0=9.5, V1=2.0.
Measure only the coherent L=1, M=0, exchange-odd vector trial.
Previously sealed scalar evidence belongs exclusively to comparison.

Production excludes full Fock enumeration, interacting spectral information,
matrix exponentials, deterministic complete-order sums, reference inputs,
historical observations and fitted parameters.

## 2. Physical construction

Let V be the orbital spin-2 representation, k the down count, X the
vacuum-fixed flavor exchange, F the filled up state and S_minus the
orbital-scalar down-creation up-annihilation operator.

At fixed k the orbital representation is End(wedge^k V).
The wedge-square decomposition is V3 plus V1. The rank-one multiplicities
for k=0 through 5 are (0,1,2,2,1,0). The mixed wedge irreps cannot couple
to rank one. Exchange folding leaves three states at fixed M=0 and p=-1.
Rotational degeneracy is separate.

Use representatives

    A1 = -sum_i m_i c†_id c_iu F / sqrt(10)
    A2 = S_minus A1 / sqrt(3)

where m_i=i-2. A1 is a rank-one orbital tensor on a singlet and a flavor
highest weight of spin 3/2.

For x=(r,s), y=(i,j), r<s and i<j, use the isometric convention

    |C> = sum_xy C_xy c†_rd c†_sd c_ju c_iu F.

Define W_xij as the signed wedge incidence tensor, positive at (r,s)
and negative at (s,r). Build the normalized ordered pair projectors p4,p3
using the contract binomial vectors. Define

    U = V0 p4 + V1 p3
    P3 = (W/sqrt(2)) p3 (W/sqrt(2))^T
    P1 = I - P3
    T_xx = m_r + m_s
    A = -T/sqrt(30)
    B = A (P3/sqrt(14) - sqrt(14) P1).

Here W is flattened only for the wedge projection. The traces of T²P3
and T²P1 are 28 and 2. Thus A and B are orthonormal. A represents A2.
B represents the orthogonal flavor-spin-1/2 state B2.

Use the folded basis (C-XC)/sqrt(2) in order A1,A2,B2.
The exchange phases follow from X=i^5 exp(-i pi S_x) on five particles.

    S_minus A2 = -2 X A2
    S_minus B2 = X B2.

The ordered interaction has no half, background or physical shift.
Define

    g = (9 V0 + 7 V1)/5
    F_ij,xu = sum_k W_xik W_ujk
    U_action(C) = 2g C - sum_abij U_abij F_bj C F_ai.

The subtraction is the up-hole anticommutator. The interaction coefficients
are the following Frobenius contractions.

    u1 = g - sum_ij m_i m_j U_ijji / 10
    uA = <A,U_action(A)>
    uB = <B,U_action(B)>
    v  = <A,U_action(B)>.

Store the directly contracted entries. Independently require closure,
symmetry and the identities

    u1 = (3 V0 + 7 V1)/5
    U_action(T) = (u1 + 14 V1/5) T - 2 V1 T P3
    uA = u1 + 14 V1/15
    v = -2 sqrt(14) V1/15 < 0.

For an independent derivation define

    gX = (9 V0 - 7 V1)/5
    ell = sum_ij m_i m_j U_ijji / 10 = 6 V0/5.

The last equality follows from rotational invariance and the pair Casimir.
Represent F_ai as the sum of the two orbital-slot generators and T as
the sum of their orbital weights. In sum_abij U_abij F_bj T F_ai,
the same-slot terms give (ell + gX) T. The opposite-slot terms give
2 V1 T P3 by orbital-weight conservation and antisymmetric projection.
Subtracting both contributions from 2g T gives the stated identity.

For Q = T P1 / sqrt(2), independently check

    15 <Q,U_action(Q)> = uA + 14 uB - 2 sqrt(14) v.

Keep the directly contracted coefficients. Require independent algebraic
and signed physical validation of every entry before lock.

The folded Hamiltonian and normalized coherent trial are

    H = [[u1,       -sqrt(3)h, 0],
         [-sqrt(3)h, uA-2h,    v],
         [0,         v,        uB+h]]

    t = [1,sqrt(3),0]/2.

For a down subset I the contract trial amplitude is

    -2 sum_(i in I) m_i / (sqrt(10) 2^(5/2)).

This gives the stated fold and retains all coherent cross terms.
The connected negative off-diagonal chain supplies Perron-Frobenius
simplicity and nonzero trial support for the lowest fixed-M sector state.

## 3. Shift, rate and arithmetic

Use binary64 physical contractions and propagation. Require finite,
symmetric H, normalized t, the fixed signs and support.

The source construction checks use atol=rtol=1e-12. The trial squared-norm
check uses absolute tolerance 1e-14. These checks do not alter coefficients.
No symmetrization by averaging, clipping or fitted correction is permitted.

Compute in binary64

    a = max_i H_ii
    G = a I - H.

Require exact represented symmetry and entrywise nonnegativity.
Treat the resulting represented G as the exact dyadic input to rate
certification. The certificate concerns this represented G exclusively.
It does not certify the unrounded analytical H or eliminate subtraction,
division, propagation, insertion or restoration roundoff.

Let q0 be the exact maximum row sum of represented G and b the smallest
power of two at least max(1,beta q0).

Write G=A/d using a common power-of-two denominator. Select b by integer
comparisons with the represented beta, squaring the integer matrix A at
each doubling. At completion let m be the maximum row sum of the powered
integer matrix.

    q_star = m^(1/b)/d.

Obtain an initial approximation by shifting m left by 64b bits, applying
integer square root log2(b) times and dividing by d times 2^64.

For candidate binary64 x=u/v require exact integer coverage

    (u d)^b >= m v^b.

Use adjacent-float comparisons to select the least covering normal
binary64 q. The predecessor must fail coverage. Reject invalid rates.
The integer powers are used only for certification.

Use the same q in R=G/q, the Poisson parameter and the absolute prefactor.
Require finite, symmetric, nonnegative R and identical positive-entry
support to G. A transfer row sum may exceed one.

For exact division of represented G by certified q, define R0 = G/q.
The infinity norm of R0^b is at most one. Symmetry therefore implies
Euclidean contraction at every order.

Let eps = 2^(-53) denote binary64 unit roundoff. Under round-to-nearest
with normal arithmetic, nonnegative entries and no arithmetic exceptions,
each represented quotient incurs at most one relative rounding factor.
Each three-component recurrence uses one product and at most two additions
along any contributing path.

For the represented initial trial t and the computed recurrence w_hat,
a conservative componentwise bound at realized order n is

    (1-eps)^(4n) R0^n t <= w_hat <= (1+eps)^(4n) R0^n t.

In particular,

    ||w_hat - R0^n t||_2 <= ((1+eps)^(4n)-1) ||t||_2.

These are conditional forward-error bounds for propagation relative to
the represented inputs. They do not certify the physical assembly,
trial construction, signed insertion, Poisson parameter, prefactor,
restored moments or ratios. Signed sums require absolute error analysis
that accounts for cancellation.

The rounded transfer matrix has no inherited exact all-order contraction
certificate. Independently validate arithmetic range and accumulated
error over the frozen settings without modifying the sampler.

## 4. Stochastic measurement

Use exactly the five settings and stream identifiers of VECTOR_STAT.md.
One fresh generator per stage with PCG64([20261221,400+index,2]).
The final seed component identifies the vector trial. Physical parity
is fixed independently at -1.

For every index from -discard through 511, including discarded draws,
make exactly these random calls in sequence

    orders = rng.poisson(q * dt, size=layers).tolist()
    label = int(rng.integers(2)).

Require positive even layers with layers*dt exactly beta. Use the first
and second half sums left and right. Every order is a nonnegative integer.

    n = left + right
    w = R^n t
    c = H t
    S0 = {0}
    S1 = {1,2}.

Use the unchanged series.propagate recurrence for every realized order.
No cutoff, tail completion or deterministic order quadrature.

For the single sampled label J return

    D = 2 sum_(i in SJ) t_i w_i
    K = 2 sum_(i in SJ) c_i w_i.

The labels distinguish complementary physical down-count groups.
Both groups contain positive trial support. The third coordinate has
zero trial amplitude and nonzero Hamiltonian insertion. Keep c_2 w_2.

The mutual transfer link of coordinates zero and one preserves their
strict positivity at every order. Coordinate two vanishes at order zero
and is strictly positive at all positive orders. Require D>0.
Signed and exactly zero K are permitted.

A separate label for coordinate two would produce an identically zero
denominator. The three-group scalar partition is therefore inapplicable.

The two-group estimator uses a physical resolution of identity and the
reciprocal label probability. It adds no auxiliary noise, fitted control,
stratification or conditional label averaging.

For an analytical fluctuation check, write w_A and w_B for coordinates
one and two of the propagated trial. The difference of the two grouped
insertion ratios, in label order zero minus one, is

    u1 - uA - v w_B/w_A.

The signed insertion from the third coordinate is essential even in the
limiting positive direction. The supported insertion ratios alone cannot
establish persistent label variation.

Let d = uA-u1 > 0 and e = uB+4h-u1. Interaction positivity gives uB >= 0.
The fixed coupling identities imply e > v^2/d. In H-(u1-3h)I,
eliminating the first diagonal entry 3h leaves the Schur complement

    [[d, v],
     [v, e]].

It is positive definite. Thus the lowest sector energy strictly exceeds
u1-3h. In the limiting positive direction, equality of the two grouped
ratios would make their complete contraction equal to the first grouped
ratio u1-3h, contradicting this bound.

This argument establishes nonzero limiting label variation in exact
arithmetic without obtaining an interacting eigensolution. It supplies
no lower bound on finite-sample precision or diagnostic passage.
Individual grouped ratios are used only in this proof. Production retains
the paired moment estimator.

## 5. Exact identities and absolute normalization

Averaging the sampled label at fixed order gives

    E_J[D|n] = t^T R^n t
    E_J[K|n] = t^T H R^n t.

In the analytical construction H commutes with R. These contractions equal
the complete midpoint denominator and Hamiltonian numerator with independent
half orders. A selected coordinate group need not commute with H.

After complete label averaging the adjacent-order identity is

    K_n = a D_n - q D_(n+1).

Check it with roundoff-aware independent arithmetic. Never impose it on
individual sampled labels.

The layer orders compose exactly to Poisson(beta q) in the mathematical
sampling law. The common absolute restoration is

    factor = exp(beta (q-a))
    Z = factor Dbar
    K_absolute = factor Kbar
    E = Kbar/Dbar.

The analytical absolute moments are unbiased. The finite-sample energy
ratio has no general unbiasedness guarantee. The target total projection
is beta with halves beta/2. Exact layer composition introduces no Trotter
bias.

For the analytical normalized trial and exact contraction rule,

    0 < D <= 2
    |K| <= 2 ||H||_infinity.

These are absolute bounds. They establish neither relative precision nor
the adequacy of observed tail coverage. Binary64 reconstruction must
distinguish analytical identities from represented arithmetic.

## 6. Interface and evidence

The sole CLI form is

    python -B -E -s vector.py STAGE ABSOLUTE_NEW_DIR

Require an absolute fresh directory with an existing parent.
Use exclusive creation. The only successful output files are vector.jsonl
and summary.json.

The source API is

    interaction() -> (u1,uA,uB,v)
    block_rate(G,beta) -> (q,b)
    model(coefficients,beta) -> (H,t,q,R,b)
    moments(R,t,c,order,label) -> (D,K)
    sample(path,config,coefficients) -> sector summary
    main(stage,destination)

Every raw record is

    [index,orders,left,right,label,D,K].

Preserve every realized layer count, order multiplicity, sampled label and
discarded record. Failed draws retain available random objects and null
moments. Missing fields caused by an interrupted draw invalidate the stage.
Preserve partial files and failures even if recording itself fails.

Top-level summary fields are method, stage, stream, N, Ne, h, V0, V1,
beta, dt, discard, keep, rng, python, numpy, raw_moments, summary_Z_K,
columns and vector.

Use method vector-v1, raw_moments reduced and summary_Z_K absolute.

The vector dictionary contains seed, parity, L, M, layers, H, trial, rate,
shift, block_power, absolute_prefactor, D_reduced, K_reduced, Z, K and E.
Use integer parity=-1, L=1, M=0 and integer block_power.

Use math.fsum for grouped and retained sums. Promote warnings and NumPy
floating-point exceptions to failures. Require positive normal rates,
Poisson parameters, prefactors, denominators and absolute norms.
Reject nonfinite inputs or moments, invalid subnormal scalar results,
lost positive support and detected loss of nonzero restored quantities.
Do not repair, regularize, substitute or retry.

The surrounding sealed procedure must preserve source hashes,
configuration, exceptions, failed attempts and completion evidence.

## 7. Independent review and decisions

Require independent signed physical verification of the complete
fixed-M multiplicity, exchange operator, orbital closure, particle-hole
orientation, both central ladder phases, interaction contractions,
analytical sign identities and coherent trial expansion.

Independently verify the represented dyadic rate, predecessor failure,
transfer support, zero and positive orders, both boundary labels,
full insertion, midpoint and adjacent-order identities, layer composition,
absolute restoration, random call ordering and malformed-record rejection.

Require separate arithmetic and scale review, including propagation
roundoff and preservation of nonzero quantities. Validation must add no
physical measurements or reference information to production MC.

Apply VECTOR_STAT.md in full for diagnostics, covariance, Fieller analysis,
reference evidence, stage decisions, projection and final qualifications.
No scalar remeasurement or revision of prior decisions.

Freeze independently reviewed sources and effective configurations before
sampling. Stop on any required failure or unresolved gate. Preserve all
attempts. Each stage requires separate ROOT authorization after the
applicable independent locks. Keep empirical content sealed until the
authorized comparative lock and release decision.
