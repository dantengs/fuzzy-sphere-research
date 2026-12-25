# Prospective R2 symmetry supplement

CLEAN source design. Base MC pin
38209b06258dd66a9fd498a7298ffaf11b2af478.
This supplement changes the auxiliary-field sampling representation,
transition kernel and random streams only. ONEGAP_CONTRACT.md and all
scientific gates, error rules, labels, reporting requirements and staged
permissions of ONEGAP_PLAN.md remain binding. Keep inherited source
unchanged. No execution is authorized by this document.

## Exact finite-step identity

Let F exchange up and down on each orbital and fix the vacuum. Its
many-body action includes fermionic reordering signs. F is Hermitian
and F^2=1. For both pair projectors simultaneous exchange of the two
orbital indices on bra and ket preserves U. The two fermionic
reorderings cancel. Thus [H,F]=0 including the transverse field.

Write T_p for the original normalized trial, with p=+1 for D and
p=-1 for the coherent sum of the five single flips. F T_p=p T_p.
Define P_p=(1+pF)/2.

In the exact ground.model implementation the Hermitian channel
matrices satisfy B_r=s_r A_r with s_r=sign(lambda_r). For zero
channels take s_r=1 since both matrices vanish. The one-body
exponent is block diagonal in flavor with blocks

    V_up   = sum_r z_r A_r
    V_down = -sum_r conjugate(z_r) s_r A_r
    z_r    = sqrt(dt/2) (x_r + i y_r).

The imaginary identity coordinate is discarded before exponentiation.
For each channel the orthogonal involution R is

    x'_r = -s_r x_r
    y'_r =  s_r y_r.

It preserves the Gaussian measure. It takes z_r to -s_r conjugate(z_r),
including the real-only identity channel after its imaginary part
is discarded. Hence V(Rx)=F V(x) F. The transverse half-step
commutes with F, so for the actual discrete layer at every dt

    B(Rx)=F B(x) F.

The analytically integrated imaginary identity factor is a common
fixed-number scalar and is unchanged. No continuum limit, BCH
approximation or extra assumption on channel signs enters this proof.

Apply R to the ket half of a path and call the resulting involution S.
The ket product telescopes to F B_half F. With L and Rket denoting
the two propagated trial boundaries,

    W=<L|Rket>,        K=<L|H|Rket>,
    WF=<L|F|Rket>,     KF=<L|HF|Rket>,
    W(Sx)=p WF(x),     K(Sx)=p KF(x).

Therefore define

    Wp=(W+p WF)/2=<L|P_p|Rket>,
    Kp=(K+p KF)/2=<L|H P_p|Rket>.

Each is the average of the original integrand at x and Sx.
Their Gaussian integrals are unchanged separately at finite dt.
Thus the projected ratio has exactly the original discrete target.
By the triangle inequality integral G|Wp| <= integral G|W|.
This controls the absolute normalization, without guaranteeing lower
energy variance, faster decorrelation or resolved positivity.

## Representation and transition

Sample G(x)|Wp(x)|. Use z=Wp/|Wp|, n=Kp/|Wp| and log|Wp|.
The common integrated scalar cancels. Keep the original ratio of
real means. No change in absolute energy convention.

Use one determinant for the even trial and five for the odd trial.
Propagate batched QR frames retaining every determinant phase and
log-volume. Inserting P_p at the midpoint doubles the exterior sum
with coefficients 1/2 and p/2. Apply the one-body exchange to all
occupied columns. At every local cut the projection is on exactly
one side. Preserve all cross terms, including the 25 direct and
25 exchanged terms for the odd boundary. QR coefficients are restored
before coherent determinant summation. The midpoint H insertion
uses paired SVD cofactors on a common exterior scale. Individual
zero overlaps need no inverse. Preserve inherited batched QR condition
limit 1e10, coherent relative cancellation guard 1e-11 and midpoint
consistency tolerance 1e-8. No clipping or regularization. Singular
individual terms of a coherent sum are handled by the cofactor
formula, never by replacing their determinant with a floor.

Each complete sweep contains exactly one original-size random-direction
local pCN scan and one low-frequency proposal. Local step is 0.8.
The auxiliary coordinates retain the inherited order (time, real or
imaginary, channel). The unused imaginary identity coordinate remains
a Gaussian nuisance coordinate in the local scan and is untouched by
the low-frequency proposal.

For L total layers, freeze the two orthonormal time modes

    u_t=1/sqrt(L),
    v_t=sqrt(2/L) cos(pi (t+1/2)/L), t=0,...,L-1.

For each active real coordinate independently, write Q=[u,v].
Replace the coefficient vector c=Q^T x by

    c'=sqrt(1-a^2)c+a eta,  a=0.5,  eta ~ N(0,I_2),

leaving orthogonal components unchanged. Draw one (2,50) standard
normal array per global attempt in C order. Ignore the noise for
flattened coordinate 25. Rebuild the candidate layers and evaluate
both full projected weights using stabilized propagation.

Both proposals preserve the Gaussian reference measure. Each
Metropolis test uses min(1,|Wp_new|/|Wp_old|). Uniform random
forward or backward scan makes the local kernel self-adjoint since
its two directions are adjoints. Global pCN Metropolis is self-adjoint.
Draw an independent fair order bit for every sweep, global first
if the initial uniform draw is below 0.5. The resulting kernel is

    (Klocal Kglobal + Kglobal Klocal)/2.

It is reversible for the projected target. Measure once after both
updates on each retained sweep. Rebuild the two final midpoint frames
for that single measurement. Two parity contractions form one
observable and one retained record. No intermediate measurements.

## Fixed scope and streams

Reuse base.STAGES and base.KEEP unchanged. Initialize each path from
independent standard normals using PCG64([20261221,100+sid,trial]).
Trial 0 is even and trial 1 is odd. No seed selection or pooling.

| stage | stream | beta | dt | discard | keep per trial |
|---|---|---|---|---|---|
| pilot | 101 | 0.5 | .025 | 64 | 512 |
| warm | 102 | 0.5 | .025 | 128 | 512 |
| middle | 103 | 1 | .025 | 128 | 512 |
| long | 104 | 2 | .025 | 128 | 512 |
| fine | 105 | 2 | .0125 | 128 | 512 |

The first prospective sampling diagnostic is at most pilot, subject
to independent review, all prerequisite gates and separate authority.
No change to total sweeps, retained samples, trial count, coupling,
projection windows or number of stages. Computational cost per sweep
increases. Make no speed or precision claim before verification.

## Records and independent comparison

Use Python 3.9.25, NumPy 2.0.2 and SciPy 1.13.1. Retain all original
single-thread, isolation, sealing, provenance and failure requirements.
Keep even.jsonl, odd.jsonl and summary.json layouts exactly unchanged.
The acceptance fraction is local accepted layers divided by L.
Do not mix global acceptance into that fraction.

Separate even_updates.jsonl and odd_updates.jsonl each contain
[sweep,global_accepted,global_first] for every discard and retained
sweep. The last two fields are JSON booleans. They are sealed
diagnostics, without new scientific thresholds or selection rules.

The CLEAN comparison role must independently pin and review the R2
MC identity and expected stream metadata 101 through 105. The old
comparator checks its original pin and stream numbering. Do not
mislabel R2 inputs to satisfy that check. All inherited statistical
and physical decisions remain unchanged, including the four windows,
strict variance rules, three-series ESS, phase tests, absolute ED
uncertainty propagation and the distinction between finite-setting,
conditional projected and unconditional conclusions.

## Minimum independent validation

Review the source delta and exact finite-step proof before execution.
The added tests reuse the inherited independent signed-basis assembly
and exterior minors only in validation. No eigensolver or reference
state enters production. Synthetic RNG prefixes cover both scan
directions and both kernel orders independently of scientific data.

Require the following checks for both boundaries where applicable.

1. Signed Fock exchange squares to identity, commutes with independently
   assembled H and acts with the prescribed parity on each trial.
2. Channel signs, Gaussian involution, single-layer exchange covariance
   at both prescribed dt values, and inactive imaginary identity.
3. Direct and exchanged amplitudes, paired-path identities for W and K,
   projected normalization and H insertion on a physical pilot path.
   Include singular cross overlaps at identity and reject unresolved
   opposite-parity cancellation.
4. Mode orthonormality, frozen inactive coordinate, independent proposal
   reconstruction and Gaussian forward/reverse exponent identity.
5. Independently replay complete composite sweeps with direct signed
   amplitudes for all order and direction combinations. Check accepted
   paths, cached layers, local rates, global decisions and final paired
   observables. Use inherited test_onegap.close tolerances.

The added validation entry point for ROOT on a verified epyc9755
allocation, using a fresh private attempt directory A, is

    python -B -E -s -m unittest test_symmetry >"$A/symmetry-check.log" 2>&1

Retain the inherited prerequisite checks and their independently
verified provenance. This supplement requires no rerun of unchanged
components solely because the new module has been added.

The sampling CLI, only for a separately authorized eligible stage, is

    python -B -E -s symmetry.py pilot "$A/mc" >"$A/run.log" 2>&1

Use the exact reviewed runtime executable and sealed scheduler streams.
No scientific execution by the author or reviewers. ROOT executes
only. Require clean external completion attestations. Preserve every
failed attempt. Stop on unresolved weights, exceptions, warnings,
missing records or failed gates according to the inherited plan.
No automatic retry, larger sample, alternate seed, additional coupling,
third time step, production expansion or second gap.
