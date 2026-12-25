# DQCP v2: independent, fail-closed design

Status: research implementation. A module or result is validated only when the specified tests and required physical controls have passed. This directory must never import `so5_sphere_qmc`, `cpp_cpu`, `cuda_gpu`, `cluster`, or `scripts`; files there are frozen references, not runtime dependencies.

Implementation status and measured limitations are recorded in `TURN4_STATUS.md`. The contracts below are targets: having a module does not imply all its controls are integrated or validated. In particular the current singlet kernel is not established to be O(N^3), and high-precision spot checks do not provide rigorous whole-path error bounds.

## Conventions and model

There are N orbitals, 4 fermionic flavors ordered (up,0), (up,1), (down,0), (down,1), and 2N particles at half filling. The trial determinant occupies (up,0) and (down,1) for every orbital; it has Q12=Lz=0. In unit contact-pseudopotential convention H=H_den-g H_pair, 0<=g<=4. `model.py` provides log-gamma highest-spin Clebsch-Gordan coefficients, transfer kernels and O(N^3) band factors. The independent ED constructs pair annihilators from fermionic bit operations, not from a Monte Carlo estimator. State normalization, all normal-order constants and flavor ordering are interface data and are tested explicitly.

## Transfer and stable linear algebra

`propagator.py` implements the historical `strang2_sym` palindromic ordering of four Pauli channels with couplings (1-g/4,-g/4,-g/4,g/4). This name does not assert second-order convergence: the noncommuting modes within each Gaussian exponential give a generic local O(dt^2) error and global O(dt) error. Repeated stages have independent Gaussian coordinates. There are seven stages for 0<g<4, five at g=4 and two at g=0. Individual factors and products support shapes `(chains,2*N,2*N)`; batched results must agree with independently evaluated individual chains to roundoff. Pseudo-unitarity uses J=diag(1,-1,...), with B^dagger J B=J, and the particle/hole dual identities require explicitly documented endpoint conventions.

`stabilization.py` must use scaled QR/UDV transport, report residuals and cross-cut log determinants, and reject unresolved overlaps and ill-conditioned propagation. Local residuals alone do not prove long-product accuracy; until full-space transport error bounds are implemented, such results are diagnostic and cannot be marked certified. No silent fallback may certify a failed computation.

`sampler.py` uses pCN; optional MALA is separate. Adapt only during warmup. Derive each chain's RNG from a root seed and stable task/chain identifiers, independent of batch size and worker count. Preserve chain identity and per-block weighted numerators, denominators, endpoint 1-points and 2-points. Adjacent B1/B2/B3 blocks are not assumed independent.

## Operators, correlators and spectroscopy

`operators.py` provides immutable operator specifications, pair modes V0/V2/V4, and a typed extension interface. SO(3), SO(5), parity and normalization claims need independent finite-space generator/commutator tests. `correlators.py` measures reflected multi-anchor pairs, retaining per-time 1-point values. For each delete-one-chain replicate reconstruct the weighted connected correlation before nonlinear fitting. Cross-chain products are unbiased under independent chains and deterministic weights; random-weight ratios are not asserted to be exactly unbiased.

`geometry.py` plans using physical tau and pilot x=tau*E_J/2, with explicit pilot provenance and uncertainty. For arbitrary fixed g this is an energy ratio, not a proven CFT coordinate. Plan x_max approximately 2--2.5 plus training/difference margin, without index-based windows or a hidden 1/g fallback. Projection buffers use trial-sector gaps and require independent multi-Theta checks.

`analysis.py` compares connected raw fits, exp+c where identifiable, and delayed GEVP with distinct training and validation chains. Time windows on the same configurations are correlated, not independent holdouts. No automatic priority establishes the lowest state. Fixed weights are shared for B3-B2 paired drift. Descendant GLS reports chi-square, rank, covariance and conditioning; unacceptable model fit makes DeltaS_desc UNRESOLVED. The same applies when plateau, dt vs dt/2, multi-Theta, numerical, or model-dependence gates fail.

## ED and gates

`ed.py` uses explicit fermionic sectors for N=2..5, including spin changes 0,+/-1,+/-2. Arbitrary-anchor finite-Theta one- and two-point functions require operators mapping source and target sectors, including disconnected subtraction. Full spectrum refers to a stated sector; all accessible sectors and selection rules require verification. L, C2 and parity classification must be generated and checked, not inferred from energy ordering. External N=5,8 reference tables must be checked for same g and hashed; g=4 cannot be replaced by g=10.

Validation is staged: (1) exact coefficients, dense kernel, factor symmetry, batching and stable matrix algebra; (2) independent many-body Hamiltonians, operator algebra, finite-Theta anchors; (3) chains vs ED at matched g, dt and Theta with whole-chain uncertainty; (4) controlled dt and Theta extrapolation, physical fit windows and held-out overlaps. No unresolved stage may be advertised as a successful PQMC-vs-ED benchmark. Large-N production requires the small-system gates to pass first.

## Mathematical and interface contracts

For a,b in 0..N-1 define

    CG_N(a,b)^2 = binom(N-1,a) binom(N-1,b) / binom(2N-2,a+b),
    K_d(i,j) = CG_N(i+d,j) CG_N(j+d,i),  F_d.T F_d = K_d.

The sum of F_d storage is O(N^3); dense validation vertices require O(N^4) storage and are not the production layout. `contact_cg`, `contact_kernel`, `orbital_bands` and `trial_frames` return dimension-checked values; cached factors are read-only. The spinless orbital generators obey `[Lz,L+]=L+` and the pair mode with relative angular momentum k has pair spin N-1-k. Its many-body scalar is the sum of mode pair-density operators. Single-particle SO(5) generators obey `T Omega + Omega T.T = 0` and `Tr(Ta Tb)=delta_ab/2`. Many-body C2 must retain all intermediate flavor sectors before projecting back. P_raw is the particle-hole map; `P_phys=P_raw(state)*P_raw(vacuum)*(-1)^L` applies only to resolved symmetry eigenstates and the stated convention.

For a retained channel c and substep h, independently sample x_q~N(0,1), build V(x)=sum_q x_q V_q, and apply

    B_c(x,h) = exp(sqrt(-2*h*lambda_c) V(x) tensor sigma_c).

Stages are multiplied in the documented order, with a distinct x for each occurrence. The fixed-configuration one-body propagator can be lifted to Fock space and tested against exp of its lifted generator. It is *not* equal to exp(-dt H) until Gaussian averaging and the appropriate scalar/normal-order shifts are included. N=2 derivative checks use centered charge and establish H_HS=H_ED-6 I in that sector for g=0,1,4; this numeric constant must not be extrapolated to other N without derivation.

For source/target Hamiltonians H_s,H_t and t1<=t2, the anchor-specific unconnected correlator is

    <trial| exp[-(Theta-t2) H_s] O_late exp[-(t2-t1) H_t]
            O_early exp[-t1 H_s] |trial> / Z,
    Z=<trial|exp(-Theta H_s)|trial>.

Shapes are `O_early: source -> target` and `O_late: target -> source`. `ed.finite_theta_matrix` returns a late-by-early matrix and endpoint 1pts only when the caller explicitly identifies the two sectors. Non-Hermitian Hamiltonians and inconsistent dimensions fail closed. For the MC estimator, anchor pairs and their individual 1pts must be retained; subtracting a product of averages over different endpoints is not equivalent when the projector state is nonstationary.

The main sampling export has identifiers `(task, chain, block, sweep_start, sweep_end)`, RNG provenance, a fixed configuration fingerprint, and for each channel the per-time weighted 1pt numerators, per-pair weighted 2pt numerators and weight denominator. Main-window and block windows must be reproducible without subtracting already-normalized ratios. Weighted cross-chain 1pt products and random denominator ratios have finite-sample effects; re-evaluate them in every whole-chain delete-one replicate. For any ratio E_a/E_b, use paired replicates rather than independent error propagation. Record autocorrelation estimates as diagnostics, not proofs of equilibration.

GEVP requires `C(td) v = lambda C(t0) v` at physical training times, with an explicit retained-metric eigenspace and conditioning. Freeze each training vector before applying it to independent validation chains. Difference correlators multiply spectral weights by `1-exp(-E*delta)` and may amplify high-energy contamination; they are diagnostics rather than an automatic preferred output. Raw, exp+c and GEVP fits must record covariance handling, parameter constraints, window selection, replica failures and alternatives. Exponential-plus-constant and two-exponential fits are conditional models, not automatic physical diagnoses of a pedestal.

Each numerical output must retain `status`, `estimate`, statistical uncertainty, uncertainty method, source and target sectors, symmetry checks, fit/train time ranges, convergence diagnostics, dt and Theta comparison IDs, complete input hashes, and unresolved reasons. A positive gap or small conditional SE alone is never a pass. The chosen chi-square/plateau thresholds and comparison tolerances are specified before observing validation results, with cross-channel correlations and multiple testing considered. B2/B3 comparisons reuse the same model and common weights on the same chain IDs; reoptimized weights require a separate estimand and separate diagnostics.

## Batch, reproducibility and acceptance details

Single-chain and batch computations must produce the same per-chain output within a tolerance justified by operation order; chains are not allowed to exchange samples or RNG state. Future `sampler.py` will derive a deterministic RNG stream from a versioned root seed plus stable task and chain IDs; dividing the same chains into different batches or worker counts must reproduce their streams. BLAS thread count and library versions are captured, but bitwise equality across distinct BLAS implementations is not promised.

Run deterministic tests for N=2..5 and g=0,1,4, including kernel reconstruction, fermion signs, pair modes, full-sector ED, spin-changing finite-Theta matrices, one-body Fock lifts, pseudo-unitarity, dual Green relations, cross-cut checks and adversarial conditioning. Compare N=5,8 to the same-g external ED files when present. The N=8 and g=4 references may need to be generated independently; missing data is `UNRESOLVED`, never a guessed interpolation. Next, stochastic N=2..5 checks must establish agreement in predeclared uncertainty budgets with independent runs and warmup, followed by dt and Theta controls. Only then can the gate approve larger N.
