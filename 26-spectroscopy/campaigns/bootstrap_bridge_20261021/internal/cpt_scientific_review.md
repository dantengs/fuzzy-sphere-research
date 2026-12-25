# CPT / descendant review (2026-10-22)

Verdict: the proposed descendant correction is algebraically correct in its stated two-term operator model. It is useful as an independently measured sensitivity analysis, not yet a certified removal of all finite-size effects. Six sizes on a size-dependent coupling path do not establish an asymptotic fixed-point OPE or a universal fitted exponent.

## Sources actually read

- [2602.04958v1, section 4](https://arxiv.org/html/2602.04958v1#S4), especially equations 4.4, 4.6, 4.9 and 4.12. Its overlap analysis assumes appropriately improved states and tuned relevant/slightly irrelevant deformations. The local-operator denominator contains time-derivative contamination even for diagonal external states. Its Ising extrapolation procedure cannot be transferred as an unconditional exponent prescription.
- [2504.00842v2, section 5.5.1](https://arxiv.org/html/2504.00842v2#S5.SS5.SSS1): distinguishes leading RG scaling from curvature-dependent microscopic matching and higher-order effects. Its section 6 also distinguishes finite-size OPE estimates from an attempted asymptotic extrapolation.
- [2306.16435v3, sections II.3 and III.5](https://arxiv.org/html/2306.16435): the walking analysis depends on both radius and a microscopic tuning parameter; its reported reference values are conditional walking-region quantities, not a demonstration of a real fixed-point infinite-size limit.

## Independent algebra and phase check

Write the retained local scalar operator as a*S + b*partial_tau^2 S/R^2. Put d=b/(a R^2), D=Delta_S and k=sqrt[D(2D-1)/3]. With a normalized canonical P^2 descendant,

    A = <vac|OS|S> proportional to a(1+d D^2),
    B/k = <vac|OS|box S>/k proportional to a(1+d(D+2)^2),
    r = B/(k A),
    C = 1-D^2(r-1)/[4(D+1)] = 1/(1+d D^2),
    d = (r-1)/[(D+2)^2-rD^2].

For equal-energy diagonal external states, the time derivative contributes zero to the numerator. Thus F_diag=C*f and f_conditional=F_diag/C. This reasoning is independent of any bootstrap target.

For the exported spherical CG convention, [P tensor P]_00=-P.P/sqrt(3). The code's box=-normalized(R10 R01 S) therefore has the correct canonical P^2 phase. The canonical norm is ||P^2 S||^2=12D(2D-1). Choosing the sign of an arbitrary numerical descendant to make r positive would not constitute this check; the implemented direct raising chain avoids that problem.

The correction has one C_S for all three S-insertion diagonal channels svv, sss, stt. It leaves sss/svv and stt/svv exactly invariant. It must not be applied to the T-insertion vvt or ttt without an independent C_T determination.

## What the measured descendant already says

Read cpt_descendant_measurement.py/json directly. From N5 to N10, r rises from 0.140059 to 0.439655, C_S falls from 1.483258 to 1.293108, and the physical P^2-state norm divided by its ideal CFT norm rises from 0.816090 to 0.982743. The generated state's energy offset from D+2 remains 0.214--0.276; the offset at N10 is 0.239058. The state has nonzero energy width.

Hence the measured state is not an exact CFT descendant. Inserting its overlap in an ideal CFT formula is an explicit approximation. Replacing D+2 by its mean energy is not a complete repair: the time-derivative overlap of a superposition depends on energy-squared-weighted overlap amplitudes, not merely the probability-weighted mean energy.

The observed kappa(S)=0 is not an independent bound on these violations. Reading the raw KK metadata gives the lowest SO(5)-singlet L1 dimensions as 4.02408, 4.00390, 3.97827, 3.95308, 3.93051, 3.91120 for N5--10, all above S. The production energy-lowering K therefore has no same-representation L1 target below S. Its vanishing follows structurally here; descendant spacing and generator norms are the more informative checks.

In the notation C=1/(1+b_den/N), the inferred b_den=N*d*D^2 changes from -1.62904 to -2.26670. A constant denominator coefficient has not been demonstrated. The bare derivative ratio N*d changes from -0.18128 to -0.28275. These drifts can reflect changing microscopic coupling, curvature terms, omitted higher derivatives, or state/generator errors; the present measurements do not separate them.

Because C remains positive, the SSS sign crossing survives. The common-factor-invariant raw ratio sss/svv changes from -2.07922 (N5) to 0.840222 (N10). Consequently the shared denominator correction alone cannot explain the unusually large relative SSS drift.

## Exponent bookkeeping

For the production convention R^2=N:

- Hamiltonian perturbation of dimension Delta_H: N^[-(Delta_H-3)/2].
- Higher local insertion of dimension Delta_A relative to S: N^[-(Delta_A-Delta_S)/2].
- A second time derivative in the insertion: N^-1; the fourth derivative: N^-2.
- Curvature times a Hamiltonian operator of dimension Delta_H: N^[-(Delta_H-1)/2], before further path-dependent tuning.

These are different mechanisms. They cannot be assigned one free universal p. A relevant S with Delta_S<3 does not produce a decaying irrelevant-power correction merely by changing the sign of its exponent.

The allowed Hamiltonian perturbations include rotational-scalar time components of even-spin SO(5) singlet primaries, not only spacetime scalar S'. The frozen N10 spectrum includes singlet spin-2 b2 at 4.87413 and spin-4 b1 at 4.90690, as well as scalar S' at 5.90420. The first two suggest corrections near N^-1, while S' suggests approximately N^-1.45. These are finite-N dimensions, not authenticated continuum exponents; the spin-4 value lying below the exact unitary bound itself illustrates this limitation. Thus S' cannot be asserted to uniquely fix the leading power.

## Minimum requirements for any refit

1. State whether the fitted intercept is conditional on a real fixed point, or is only a local reference value along the tuned path. Keep the measured g_N path in the analysis; stress/current tuning does not prove the relevant S scaling field vanishes.
2. Keep C_S independently measured, correlated across its three channels, and include its state/generator/truncation uncertainty. Present both original and conditionally corrected data. No fitted channel-specific C_S.
3. Use a small, declared set of exponent hypotheses justified by allowed perturbations. Do not optimize a free p from six points and call it universal. Do not combine enough close powers to saturate the data.
4. Report design-matrix conditioning, parameter correlations, window dependence and genuine prediction/held-out checks. A low residual or the number of printed digits is not evidence that the asymptotic regime has been reached.
5. Check that retained corrections decrease and that denominators have no near-zero values. Test truncation sensitivity without selecting a model by closeness to bootstrap values.
6. Keep N11 as a separately authenticated validation point if used; it is outside the frozen N5--10 blind release. Keep the SSS common sign, avoid pointwise absolute values, and retain an unconverged label if the intercept remains model-sensitive.
7. A walking beta function at fixed bare coupling is a partial derivative with respect to log R. Along g_N, an additional tuning-path derivative appears. A logarithmic or walking fit along that path does not define a reliable N=infinity CFT OPE.

No production files were changed and no fit was chosen using the bootstrap target.
