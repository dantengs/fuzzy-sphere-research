# Blind SO(5) OPE conversion derivation, 2026-11-08

This work was created from the specified frozen crossing file, orthonormal SO(5) tensors, primitive solver blocks and implementation source, raw EFM_SE/Spectrum, and raw N=12 matrix elements. No previous conversion CSV, review report, analysis WLS, or manuscript conversion statement was consulted. The catalogue was initially inspected for its schema (including existing derived column names); no precomputed derived columns were used in the calculation. The stress calculation independently reads binary edges and only afterwards compares primitive catalogue columns.

## Main convention and result

Let C_ab^{R,A} be an isometric internal CG tensor, sum_ab C_ab^{R,A} C_ab^{R,B}=delta_AB. Let lambda_iso,STF multiply this CG and a spatial tensor with unit STF-state norm. The parsed solver amplitudes satisfy, in magnitude,

    |b_abR,ell| = G_abR |lambda_iso,STF_abR,ell|,
    G_abR = (d_R/(d_a d_b))^(1/4),

for every allowed channel in this fixed crossing definition. There is no additional spin-dependent magnitude factor for unit-STF lambda. Signed use requires fixed operator phases, internal CG ordering, and the solver's odd-spin point ordering. Bose-forbidden entries are not conversion factors.

The table's primary direct-conversion columns are `total_STF_to_solver_exact` and `total_STF_to_solver_numeric`. It contains 75 rows: 15 channels times ell=0,...,4; 52 allowed and 23 forbidden. The separate `total_h_to_solver_*` columns are diagnostics for the explicitly defined harmonic intermediate

    M = me/(Z C),  h = sqrt(2 ell+1) M.

This h is not assigned the project's potentially overloaded symbol f. For unit Y_lm harmonics and the normalization 1/sqrt(4 pi),

    M = lambda_iso,STF sqrt[kappa_ell/(2 ell+1)],
    kappa_ell = ell!/(2 ell-1)!!,
    h = lambda_iso,STF sqrt(kappa_ell).

Thus the diagnostic h-to-STF factors for ell=0,...,4 are 1,1,sqrt(3/2),sqrt(5/2),sqrt(35/8). These must not be applied a second time to an already unit-STF coefficient.

## Fresh group construction and absolute scale

`derive_group.py` builds the 14 real orthonormal 5x5 STF matrices, induces the SO(5) generators by commutators, and diagonalizes the two-particle quadratic Casimir. The resulting projector ranks and exchange parity are:

- vv: 1 even, 10 odd, 14 even.
- ss: 1 even.
- tt: 1,14,35,55 even; 10,81 odd.
- sv: 5, all ell.
- st: 14, all ell.
- vt: 5,30,35, all ell.

The standard Casimir in this script is twice the C2 convention used by the fuzzy-sphere metadata. The two dimensions 35 are distinguished by their external pair and Casimir. Fixed crossing representation strings are provenance labels, not representation dimensions: vt 50 -> dimension 30, vt 64 -> dimension 35; tt 175 -> dimension 81, S84 -> dimension 35, S105 -> dimension 55.

Writing P_R = sum_A C_A C_A^T, each orthonormal invariant is Q_R=P_R/sqrt(d_R). Hence lambda_iso^2 P_R becomes lambda_iso^2 sqrt(d_R) Q_R. A normalized aa singlet satisfies C_ab^1=delta_ab/sqrt(d_a), so unit identity OPE has lambda_iso,aa1=sqrt(d_a). The fixed crossing file sets every corresponding identity beta to 1; this fixes the pure-aa scale, giving b^2=lambda_iso^2 sqrt(d_R)/d_a.

The mixed-pair absolute scale is fixed independently by the cross-channel identity, not inferred from row-space matching alone. In the fixed ttvv identity equation the vt recoupling coefficients are

    (1/sqrt(14), sqrt(3/7), 1/sqrt(2))
    = (sqrt(5/70), sqrt(30/70), sqrt(35/70)).

These are exactly overlaps of the normalized ttvv identity invariant with the three normalized vt projectors. Completeness sum_R P_R=I and identity beta_vv1=beta_tt1=1 require b_vtR^2/lambda_iso^2=sqrt(d_R/70), fixing the common scale. For sv and st only one irrep exists and the identity recoupling is 1, so G=1. Thus all six external pairs are absolutely anchored.

As a separate check, the numerical row spaces of Q_R plus/minus their crossed tensors reproduce the author's vv, tt, and vt fixed F/H coefficients, with largest relative residual 8.1e-16. Projector idempotency errors are below 4.3e-15 and Casimir residuals below 9e-15. These checks do not compare any equation counts or versions.

## Spatial solver normalization

The fresh `spin_solver` scripts evaluate the supplied actual polynomial block files. The convolution exponent is determined from their identity evaluation as 0.5001000000001948; the decimal 0.5001 is then verified through derivatives. Independently generated free-scalar SL(2) coefficients give C1 coefficients 1,1/2,3/16,5/64,35/1024 for ell=0,...,4. The sums of real solver blocks in even, odd, and all-spin sectors through ell=52 reproduce the analytic free correlators and nine derivative components in each sector with maximal absolute residual 1.90e-15. This tests both odd and even spatial conventions. The source and angular interpretation are documented in `spin_solver/`.

The `spin_solver` angular calculation independently constructs STF harmonics through ell=4 by imposing the Laplace equation and computing their tensor norms. It agrees with the direct stress angular integral below.

## Binary stress replay

`reconstruct_stress.py` reads little-endian Float64 OPE edges with Fortran array ordering. The source column is selected by its primitive source label; the target is the lowest singlet in the primitive L=2 spectrum. Its Delta is 2.999995996941019. The vacuum-to-phi amplitude comes from rank zero.

    Z_phi = 0.24645740871548036
    me_phi_to_stress = 0.024570191191721776
    C_vv1 = 1/sqrt(5)

For e_ij=diag(-1,-1,2)/sqrt(6), unit-STF norm, the directly integrated quantity is

    (1/sqrt(4 pi)) integral Y_20(n) e_ij n_i n_j dOmega
      = sqrt(30)/15 = sqrt(2/15).

This gives M=0.22292134779475006 and h=0.498467287304934. The isometric-CG, unit-STF reduced coefficient is 0.6104952536831957. The canonical fixed-component coefficient (same vector index, unit singlet stress state) is 0.27302177743532086, equal here to the predicted solver beta magnitude because G_vv1=1/sqrt(5).

These are a single N=12 fuzzy-sphere extraction, not a continuum extrapolation and not the bootstrap value. The independent raw-parser replay obtains parsed stress beta components (-0.20306432596013932,-2.4043086016247943,-0.5618350206386702); signs are a common state-phase choice. Nothing in the conversion derivation forces the N=12 fuzzy-sphere value to equal the bootstrap result.

## External scalar routes and ratios

For ell=0, G is the entire factor. The eight useful routes are recorded in `external_scalar_routes.json`. Their factors are:

- vvs via vv->1: 1/sqrt(5); via sv->5: 1.
- vvt via vv->14: 14^(1/4)/sqrt(5); via tv->5: 14^(-1/4).
- sss: 1.
- stt via tt->1: 1/sqrt(14); via st->14: 1.
- ttt via tt->14: 14^(-1/4).

These route coefficients multiply their own isometric-CG reduced amplitudes; one must not silently insert an amplitude from another route. Cyclic permutation implies lambda_iso,sv->v=lambda_iso,vv->s/sqrt(5), lambda_iso,tv->v=sqrt(14/5) lambda_iso,vv->t, and lambda_iso,st->t=lambda_iso,tt->s/sqrt(14), after matching phases. The resulting beta for a scalar three-point function agrees across the paired routes. A ratio of any two amplitudes transforms by G_numerator/G_denominator. In particular, beta_vvs/beta_vvt = 14^(-1/4) lambda_iso,vv1/lambda_iso,vv14.

## Raw EFM trace and limits

`efm_trace/trace.py` independently reconstructs the parser prefactors and matches 48 V/S/T raw-to-parsed rows to 2e-14 relative error. AutoCB3 takes each raw EFM vector component and multiplies it by 1/sqrt(Prefactor). It does not take the square root of a component, take its absolute value, change its sign, divide by a fitted identity coefficient, or add group/spin factors. See the exact source locations in `efm_trace/TRACE_NOTES.md`.

The group table is a convention map, not evidence that every spin/channel has a clean identified fuzzy-sphere primary. The direct binary validation here covers the named stress channel. Odd internal tensor phases and mixed insertion order require the chosen CG/point-order convention for signed use; magnitude factors are fixed. Finite-size contamination, state identification, and route-dependent operator normalization remain separate from this map. No manuscript files have been changed.

## Reproduction

Run `derive_group.py`, `make_table.py`, `reconstruct_stress.py`, `spin_solver/angular_stf_check.py`, `spin_solver/free_scalar_check.py`, and `efm_trace/trace.py` with Python plus NumPy, SciPy, SymPy and mpmath. Primitive input paths are explicit in the scripts. Generated artifacts stay inside this dated folder.

Additional independent primary-normalization check: `spin_solver/free_primary_stf_check.py` builds distinct-free-scalar bilinear primaries directly from the conformal-primary condition, computes their radial STF norms (1,2,48,2880,322560), and computes Wick three-point numerators (1,1,3,15,105). Their squared unit-STF OPEs are (1,1/2,3/16,5/64,35/1024), agreeing with the actual-block free-correlator weights without assuming a collinear normalization interpretation. This closes the independent link from the numerical block test to unit-STF coefficients. Include this script in reproduction.
