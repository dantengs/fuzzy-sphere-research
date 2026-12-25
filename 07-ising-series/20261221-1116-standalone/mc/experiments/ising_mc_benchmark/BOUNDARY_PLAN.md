# boundary-v1 | Independent stochastic boundary-label projector

## 1. Scope and binding

Prospective source specification, subject to independent review and lock.
No execution, stage transition, submission or release authority.

Worktree E:/AntigravityFiles/DQCP_PQMC/.worktrees/ising-onegap-boundary.
Branch codex/ising-onegap-boundary.
Source directory experiments/ising_mc_benchmark.
Immutable physics base d8311c851ec21956dddc1d4365874070e36b5318.
Independent ED pin 4b38d211788554bb598158ecfc089fcd439865bc.

Bind ONEGAP_CONTRACT.md and SERIES_STAT.md in full, except the explicitly
replaced representation, rate, stream identifiers, raw schema and associated
mathematical bounds below. Preserve all thresholds, decision rules, missing
evidence markers, independent locks and safeguards. Earlier methods and
records remain unchanged.

Use only N=Ne=5, h=3.160, V0=9.5, V1=2.0. The only energy observables are
the absolute even and odd trial energies and odd minus even gap. Preserve
the global ground and lowest L=0 exchange-odd asymptotic definitions.

## 2. Immutable physical construction

Import series.py from the pinned source. Use its interaction() and model()
for the signed particle-hole contraction, ordered pair projectors, folded
Hamiltonian, simultaneous complement gauge reversal and normalized trials.
Use its propagate() and encode() utilities unchanged.

Preserve both ordered interactions, vacuum-fixed exchange, all coherent
odd-trial cross terms, full Hamiltonian insertion and total-energy convention.
No physical offset, background, rescaling or altered boundary state.

The four component order is the folded A0, A1, A2, B2 basis. The fourth
trial component vanishes. Its Hamiltonian insertion component must be kept.

No MC access to reference outputs, reference source inputs containing solved
quantities, interacting eigeninformation, historical observations or tuning
data. No full Fock enumeration in production, matrix exponential, spectral
computation, deterministic order quadrature or tail completion.

## 3. Frozen block rate

For each parity independently obtain H and normalized t from series.model.
Discard the old transfer matrix and old sampling rate.

Define

    a = max_i H_ii
    G = a I - H
    q0 = max_i sum_j G_ij
    b = smallest integer power of two >= max(1, beta q0)
    q* = ||G^b||_infinity^(1/b)

Require symmetric H and entrywise nonnegative G. Require q0 positive.

The implemented q is the least binary64 value greater than or equal to q*,
using the represented binary64 entries of G as exact dyadic inputs. Use
this same q for the transfer matrix, Poisson proposal and normalization.

The rate construction uses integer-scaled repeated squaring. Write G=A/d
with a common power-of-two denominator. Compute b using exact integer
comparisons with the represented beta. Repeatedly square A with Python
integers to obtain m=||A^b||_infinity. No intermediate matrix enters
propagation or a measurement.

Obtain an initial root approximation by shifting m left by 64b bits and
applying integer square root log2(b) times. Divide by d times 2^64.
Certify the least covering binary64 value with adjacent-float comparisons.
For candidate x=u/v the exact coverage condition is

    (u d)^b >= m v^b.

Reject invalid or nonnormal positive rates. The certification changes
neither the physical Hamiltonian nor the stochastic target. It supplies
a deterministic numerical rounding rule without a fitted tolerance.

Set R=G/q. A row sum of R may exceed one. Do not apply a substochastic
row check to R.

In exact arithmetic ||R^b||_infinity <= 1. For n=kb+r, 0<=r<b,

    ||R^n||_infinity <= ||R^r||_infinity
                      <= max(1,q0/q)^(b-1).

A sharper all-order bound follows from symmetry and the block norm.
The induced Euclidean norm of R is at most one, hence ||R^n t||_2<=1.
This analytical fact requires no numerical spectral calculation.

## 4. Stochastic representation

Use the following complete schedule without any extra measurements.

| Stage | Stream | beta | dt | Layers | Discard | Retain per parity |
|---|---:|---:|---:|---:|---:|---:|
| pilot | 301 | 0.5 | .025 | 20 | 64 | 512 |
| warm | 302 | 0.5 | .025 | 20 | 128 | 512 |
| middle | 303 | 1 | .025 | 40 | 128 | 512 |
| long | 304 | 2 | .025 | 80 | 128 | 512 |
| fine | 305 | 2 | .0125 | 160 | 128 | 512 |

Each stage and parity receives exactly one fresh generator

    rng = np.random.Generator(np.random.PCG64([20261221, stream, trial]))

even trial=0, odd trial=1. The parity is 1-2*trial.

For each index from -discard through 511 inclusive, in ascending order,
generate exactly the following two random objects in this order

    orders = rng.poisson(q * dt, size=layers).tolist()
    label = int(rng.integers(3))

Use this order for discarded draws too. No extra generator, stream
selection, replacement, nested sampling, stratified allocation, thinning,
pooling, controls, artificial noise or adaptation.

Let L and M be the first and second half layer sums, n=L+M, and define

    w = R^n t
    c = H t
    S0 = {0}
    S1 = {1}
    S2 = {2,3}

Propagate every realized order without a cutoff. For J=label return one
paired observation

    D = 3 sum_{i in SJ} t_i w_i
    K = 3 sum_{i in SJ} c_i w_i.

The multiplier is the reciprocal uniform label probability. Do not average
over labels in production. One order vector and one label produce exactly
one measurement pair.

Every group contains a strictly positive trial component. Every one of
the first three transfer rows connects to the positive trial support.
The fourth component becomes positive after one step and remains positive.
Thus D>0 for every allowed realization, including order zero. A computed
zero denominator is an arithmetic failure. Signed or zero K is permissible.

## 5. Exact target and normalization

Conditional averaging over J gives

    E_J[D|n] = t^T R^n t
    E_J[K|n] = t^T H R^n t.

The second identity uses symmetry of H. The fourth component contribution
in S2 is essential. The boundary partition occurs after moving H using
commutation in the complete contraction. A single group need not commute
with H or satisfy the complete-contraction adjacent-order identity.

Independent equal-rate layer orders sum to Poisson(beta q). Consequently

    F = exp(beta(q-a))
    F E[D] = t^T exp(-beta H) t
    F E[K] = t^T H exp(-beta H) t.

These equal the norm squared and full Hamiltonian numerator for
W=exp(-beta H/2)t. Each absolute moment is unbiased in exact arithmetic.
The finite-sample ratio has no general unbiasedness guarantee.

Use retained means only

    Z = F Dbar
    K_absolute = F Kbar
    E = Kbar/Dbar
    gap = E_odd - E_even.

No division by an individual boundary amplitude. No local-energy averaging.

The exact-arithmetic bounds replacing the old series bounds are

    0 < D <= 3
    |K| <= 3 ||H||_infinity.

They follow from the Euclidean contraction bound, normalized trial,
orthogonal coordinate restriction and Cauchy-Schwarz. They do not establish
relative precision, adequate tail coverage or reliable statistical errors.

The total beta is the complete propagation time. Each half is beta/2.
The exact Poisson composition introduces no Trotter bias. The fine stage
remains an independent grouping and reproducibility check.

## 6. Source API, execution contract and sealed schema

Module boundary.py exposes

    interaction()
    block_rate(G, beta) -> (q, b)
    model(parity, coefficients, beta) -> (H, t, q, R, b)
    moments(R, t, c, order, label) -> (D, K)
    sample(path, trial, config, coefficients) -> trial summary
    main(stage, destination)

STAGES values are (stream, beta, dt, discard, keep). GROUPS is the frozen
coordinate partition in Section 4. The independent test module is
test_boundary.py.

The sole CLI form is

    python -B -E -s boundary.py STAGE ABSOLUTE_NEW_DIR

STAGE is exactly pilot, warm, middle, long or fine. Require an absolute
fresh directory with existing parent. Exclusive creation of output files.
No automatic stage progression.

Maintain the pinned single-thread ResearchCluster epyc9755 environment with
Python 3.9.25, NumPy 2.0.2 and SciPy 1.13.1. Only ROOT may submit a
separately authorized allocation after applicable independent locks.

even.jsonl and odd.jsonl each contain one array per draw

    [index, orders, left, right, label, D, K]

Store all realized layer counts and the chosen integer label, including
discards. Preserve order and multiplicity. Repeated values are legitimate.
Retain a failed measurement's realized orders and label with null D and K
when the measurement calculation raises. Such a record is failure evidence
and always invalidates the stage. Never include it in inference.

summary.json preserves the series metadata fields with method boundary-v1,
new stream identifiers and the seven-column schema. Top-level fields are
method, stage, stream, N, Ne, h, V0, V1, beta, dt, discard, keep, rng, python,
numpy, raw_moments, summary_Z_K, columns, even, odd and gap.

Each parity summary stores seed, parity, layers, H, trial, rate, shift,
block_power, absolute_prefactor, D_reduced, K_reduced, Z, K and E.
block_power is integer b. rate is the certified binary64 q. The retained
reduced means are D_reduced and K_reduced. Z and K are absolute moments.

Promote warnings and NumPy floating-point exceptions to failures. Require
finite physical inputs, valid support, positive normal rate, Poisson
parameter, prefactor, denominators and restored norm. Reject nonfinite
moments, invalid subnormal scalar results and detected arithmetic loss.
Use binary64 propagation and checked restoration, with math.fsum for
group and retained sums. Do not clip, repair, regularize or substitute.

The surrounding sealed execution and comparison procedures retain warnings,
exceptions, partial files, source hashes, effective configuration and all
attempts. Missing completion evidence fails closed.

## 7. Independent prechecks

Require independent source and implementation review before any physical
sampling. Preserve the signed physical checks of the pinned series source,
including pair normalization, fermion signs, singlet closure, exchange,
both ladder elements, simultaneous complement phase, interaction entries,
coherent trials and absolute-energy conventions.

Independently check the following without reference eigeninformation.

- Exact block-power selection, dyadic row norm, upward rate coverage,
  failure of coverage by the preceding float and transfer support.
- Order zero and positive-order propagation, grouped component identities,
  inclusion of c[3]w[3], complete label average and absolute restoration.
- After analytically averaging labels, verify K_n=aD_n-qD_(n+1).
  Do not impose this identity separately on each sampled group.
- Midpoint contraction, total layer composition and both half sums.
- Generator construction, exact call order, discarded draws, layer counts,
  label support, raw indices, metadata and paired reconstruction.
- Arithmetic range, malformed records, missing slots, duplicate slots,
  failure records, incorrect normalization and fail-closed comparison.
- Independent reconstruction of all statistical and reference decisions.

Use only separately authorized sealed verification. Synthetic algebraic
prechecks and independent reconstruction must not add physical measurements.
No selection among realized streams or proposals.

## 8. Unchanged statistical protocol

Apply SERIES_STAT.md Sections 3 through 5 in full with the new paired
moments, rate and mathematical bounds specified above.

Require complete ordered records from -discard through 511. Check all
metadata, integer layer counts, exact half sums, integer labels in {0,1,2},
finite paired moments and strictly positive denominators. Exclude every
discard from inference.

Use main and short [0,512), first [0,256), last [256,512). Use contiguous
blocks of length 32 except short length 16. Preserve paired delete-block
reconstruction of the ratio and denominator, jackknife SE, bias and maximum
deletion displacement. Require positive full and deleted denominators,
finite statistics and positive energy SE in every window.

Only the main jackknife energy SE s enters physical screens. For M=512
and main E define Y_i=K_i-E D_i. Preserve

    s_iid^2 = sum Y_i^2 / [M(M-1) Dbar^2].

Require positive s_iid and report nominal iid count M. Preserve every gate

- Weight ESS at least 64 and maximum normalized weight at most 1/8.
- Influence ESS at least 64 and maximum normalized squared influence
  at most 1/8.
- Dbar greater than five denominator SE.
- Main/short energy SE and s/s_iid both in [0.5,2].
- Absolute main energy bias at most 0.5s and maximum deletion at most 2s.
- First versus last E and Dbar separately within four quadrature SE.
  Zero-SE contrasts require exact equality.

Report retained order extrema, exact Poisson(beta q) probabilities strictly
below and above them, and M times each probability. Report
max_i |Y_i|/(M Dbar). Never complete unseen orders or condition inference
on observed coverage.

Additionally report for each retained label j

    count_j = sum_i 1[J_i=j]
    weight_share_j = sum_{J_i=j} D_i / sum_i D_i
    influence_share_j = sum_{J_i=j} Y_i^2 / sum_i Y_i^2
    signed_influence_j = sum_{J_i=j} Y_i / (M Dbar).

These are descriptive sealed diagnostics only. Use the common main E.
An empty group has zero count and zero group sums. A zero total squared
influence already violates the unchanged positive iid SE requirement.
No label thresholds, balancing, conditional estimators, corrections,
additional uncertainty terms or stream replacement.

No uncertainty floor, jitter or substitutions. No Metropolis, phase,
imaginary-channel or chain autocorrelation statistics. Empirical screens
cannot exclude unobserved influential draws or guarantee coverage.

## 9. Independent comparison, stage gates and final decisions

Apply ED_REFERENCE_SCHEMA.md and SERIES_STAT.md Sections 4 and 5 in full.
Preserve independent input snapshots, separate source and reference locks,
support and completeness checks, absolute normalization, uncertainties,
distinct blockers and all missing-evidence rules.

Combine independent MC trial and stage errors in quadrature. Use no extra
gap jackknife. Add ED uncertainties for gaps and differences. Preserve
correlations when interpreting multiple screens.

For each of the three quantities at each matching total beta require

    r_b = MC_b - ED_b
    |r_b| <= 4s_b + u_b.

Report separately

    p_b = ED_b - ED_inf
    up_b = u_b + u_inf
    P_b = |p_b| + up_b.

Use target eta for u_inf. Long and fine share the continuous beta-2
reference. Require both trial gates at every stage.

Pilot is the sole initial stage. Every transition requires independently
reviewed locked PASS and separate new ROOT authorization. Warm requires
warm-pilot agreement within four quadrature SE for every quantity.
Report middle-warm and long-middle differences with errors without trend
requirements. Fine requires

    d = fine - long
    sd = hypot(s_fine, s_long)
    |d| <= 4sd
    A = |d| + 4sd.

A is diagnostic only. No convergence-order fit or additional discretization
allowance conditional on validated exact layer composition.

Report finite compatibility, grouping sensitivity and projection separately.
Require |p_2| <= s_fine + up_2 for every quantity for projection adequacy.
Preserve insufficient-projection classification. Projection and positivity
do not gate earlier stages.

ED positivity requires supported targets and gap_inf-u_inf,gap>0.
Finite MC positivity requires valid fine diagnostics and gap_fine-4s_gap>0.
Projected MC requires all stages passed, adequate projection, ED positivity,

    |MC_fine-ED_inf| <= 4s_fine + u_inf + P_2

for every quantity, and

    L = gap_fine - 4s_gap - P_2,gap > 0.

Report every signed difference and term. Preserve UNRESOLVED_NONZERO_GAP
for nonpositive limits, insufficient evidence for missing prerequisites
and NOT_YET_AUTHORIZED for stages without authorization.

Stop on any required failure or unresolved gate. Preserve all attempts,
partial records, exceptions and diagnostics. No retries, selective omissions,
additional samples, expanded physical scope or automatic transitions.
Release only authorized operational status until independent locks and an
authorized comparison and release decision.

This specification grants no authority to execute or release anything.
