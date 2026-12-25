# Independent N=12 fixed-g KK/OPE scope review

Reviewed 2026-10-02. Fixed model: N=12, Ne=24, U=1, g=0.9753477137817606. This is the already computed coupling, not an independently tuned N=12 conformal point. No coupling scan or retuning is needed for this task.

## Source and target scope

The completed Job 3059 contains 41 states in (sA,sB,L)=(0,0,0),(0,0,1),(0,0,2),(0,1,1), with counts 10,11,10,10. Preserve these source eigenvectors. New calculations should add target checkpoints and explicit source/target identities, rather than replace the source window silently.

For a rank-one generator, the angular targets and weights are:

| Source L | Target L | Weight in K² |
|---|---|---|
| 0 | 1 | 3 |
| 1 | 0,1,2 | 1/3,1,5/3 |
| 2 | 1,2,3 | 3/5,1,7/5 |

The existing `KKProjection.closure_report` helper removes the same-L target and must not be used to certify nonzero-spin closure. The validated production spin-1/spin-2 adapters include this contribution correctly.

Minimal *new angular blocks* for all original sources are (0,0),L3 and (0,1),L0/L2. Minimum useful global ceilings are:

| New target | Global energy frontier required above |
|---|---:|
| (0,0),L3 | 22.327073107357617 |
| (0,1),L0/L2 | 22.236341978616984 |

The original (0,0),L0 and L2 frontiers, 21.974946170313913 and 22.327073107357617, do not cover the highest original L1 energy, 23.091910365145498. Thus full coverage of all original 41 states also requires target-only extensions or a report naming the uncertified high source IDs. Under the conservative strict `target_frontier > source_energy` contract, the last source in any unchanged same-L target window also needs an extension or exclusion. An alternative proof based on a complete sorted lowest-eigenvalue window, positive last internal gap, and strict lowering below the last state must be explicitly justified; equality cannot silently pass a strict guard.

The lowest current candidate is E=18.416864416605975, C2=3, L1 in (0,1). Closing only this current window requires substantially less target spectrum than closing all 10 saved (0,1),L1 states. The lowest stress candidate is E=19.958677688921846, C2=0, L2 in (0,0). A global L3 frontier above it can certify a zero lowering contribution even when no same-C2 L3 state appears below it. Requiring a higher same-C2 state unnecessarily can be expensive.

Global frontier proofs must establish that the target is a contiguous lowest-energy solve (`:SR` in the pinned Hermitian solver), sorted correctly, with residual checks and a nondegenerate terminal boundary. A high energy from an arbitrary C2-selected list does not prove that lower states were not omitted. Same-C2 or global target coverage must be checked separately for every source/channel; absence is never automatically zero.

## OPE scope and normalization

The existing insertion is the local SO(5) vector density Γ²=nA−nB, using `GetDensityObs`, not the differently normalized Hamiltonian mode `GetDensityMod`. Set the same R² convention for numerator and vacuum-to-phi denominator; R²=N agrees with the accepted route. All finite-size coefficients should report their numerator, denominator, phase convention, and source states.

Paper factors multiplying |M/M0phi| are: phi-phi-S: 1; internal SO(5) rank-two tensor T55: sqrt(5)/2; spacetime stress: sqrt(15/8). Do not confuse the internal tensor (C2=5,L0) with stress (C2=0,L2).

The current OPE from this Γ² insertion requires (sA,sB)=(1/2,1/2), L0/L1, weight (1,1), and factor sqrt(3). The integer (0,1),L1 current by itself does not furnish the accessible phi-to-current contraction. Those two half blocks are therefore the minimal additional spectra for the established phi-phi-J route. They also supply an independent tensor check with factor sqrt(2). Their equal energies/C2 with integer-block partners are useful independent identity checks.

Generic density matrix elements are finite-size reduced matrix elements. K²≤0.25 alone does not turn an arbitrary excited state into an established CFT primary. Unprojected and KK-projected OPE estimates must be distinguished, and KK mixing requires consistent rotation of both matrix-element legs and the denominator. Other OPE channels require their own calibrated insertion and normalization; do not infer them from Hamiltonian or KK-generator amplitudes.

## Scientific gates

1. Reuse the pinned N12 segment basis only with its payload SHA, dimension, model, package and C2 phase identities. N12 uses the even-N C2 cross-density coefficient +0.5.
2. Preserve the corrected generator pairing conventions: m reversal, (-1)^m mode phase, and (-1)^rank coupling restoration. Reuse the validated module rather than re-derive a simplified pair insertion.
3. Refit generator coefficients at this N and fixed g from full vacuum image Gram and the singlet-to-descendant constraint. Do not reuse N10 or N11 numeric coefficients. Keep strict energy lowering E_target < E_source−1e−10.
4. Record the chosen current energy scale, singlet energy, derivative candidate energy, derivative gap, calibration constraint and vacuum leakage. A forced calibration identity is not an independent derivative check. Compare predicted one-unit descendant gap and matrix-element relationships separately.
5. Check K² Hermiticity/PSD, angular weights, reverse reduced-matrix-element relations, nonfinite outputs, source orthogonality, H/C2 residuals, and target energy guards. Record the projected state's H mixing residual.
6. C2 alias testing must be global rather than limited to available subgroup blocks. For C2=1/2[l1(l1+3)+l2(l2+1)], all observed source labels {0,2,3,5,6,9,10,14} uniquely identify integer SO(5) highest weights; the first integer alias is C2=15, shared by (3,3) and (4,1). Still preserve raw C2 and representation convention.
7. Fixed-g N12 outputs are finite-size estimates/candidates, not a continuum extrapolation or a tuned conformal point. Separate angular closure, energy-window closure, low-K² status, parity identity, and conformal interpretation in output labels.

Independent raw-spectrum arithmetic gives alpha=2/(EJ−E0)=0.6534526519255204, Delta_phi=0.584234214286920, Delta_S=2.806361346111192, and Delta_stress=3.007501971568770. The lowest singlet L1 candidate has alpha(E_dS−E_S)=1.076884054034224, a 7.69% derivative-gap deviation from one. The generator fit may impose its normalization constraint but must not hide this separate finite-N diagnostic.

If the postprocessor includes singlet/tensor insertions, reuse the later accepted routes in `ope_n11_singlet_route` and `ope_tensor_zhou`; the early density route's operator-scope table predates those additions. In particular, `tensor_g_fierz_couplings` is the accepted actual-state-gated Q_G helper. The generic word-split `tensor_couplings` passed local Terms but failed actual-state tests and is unsuitable as a production replacement. Q_G needs the same corrected pairing m phase. Set the T_G state phase with its vacuum Q_G response before signed STT; the G-channel TTT trace Clebsch is 3/sqrt(20), with isometric conversion sqrt(27/20). Keep the Γ²-anchored S phase and response-aligned S phase separate and propagate sign changes to phi-phi-S, SSS, and STT together. Center singlet diagonal matrix elements by subtracting the vacuum expectation. A stress-null two-candidate response fit and normalized condition number should be reported, and cross-insertion STT disagreement remains a finite-N systematic, not a solver failure or a calibrated CFT coefficient.

## Implementation review status

The parent implementation plan now adds seven integer targets: (0,0),L0–L3 and (0,1),L0–L2, initially requesting k24, plus the two half-sector OPE blocks. This addresses the angular and same-L target-extension needs. The value k24 is a starting request; numerical frontier/gap receipts must establish actual coverage before all 41 states are reported as closed.

The first static pass of `code/run_n12_postprocess.jl` confirmed:

- Correct angular weights, explicit same-L channel, strict lowering, per-channel excluded IDs, and original-source preservation.
- Correct Gamma2 normalization factors and rotation direction Q_target' M Q_source, with raw and projected estimates in separate files.
- A refit at this N/g, separately recorded derivative-gap discrepancy, explicit finite-N candidate labels, and no coupling adjustment.
- Extended same-L target handling was repaired to use basis overlap B=V_target' V_source for the rotation/identity ambiguity, instead of a square identity. Direct same-L Hermiticity checks apply only to identical source/target windows.

Items sent to the implementer for correction/validation: enforce and record positive terminal gaps before global empty-C2 certification; compare c2_phase_sha in cross-root model identity; rename the mu diagnostic that includes raising transitions as nonlowering rather than same-energy; preserve an independent extended-target phase/basis validation when reverse conjugacy cannot directly compare rectangular matrices. A separate worker owns the (0,1) current KK complement and half-sector phi-phi-J. Runtime physics outputs and that current adapter remain to be independently reviewed.

Second static pass confirmed the first three items were fixed. Window loading now requires terminal gap >1e-6 or a complete Hilbert-space eigensystem; cross-root metadata includes C2 helper, source, element type and Hermitian-solver identity; the loaded package source tree and spectrum runner are hashed; the mu diagnostic is labeled nonlowering. The expanded-target path still needs a low-N numerical replay with independent target signs/rotations, because direct reverse conjugacy is only evaluated for identical reversed source/target payloads. No remaining obvious normalization/formula blocker was found in the bounded Gamma2 and (0,0) KK adapter at this pass.

The current adapter `code/current_kk.jl` was then reviewed. It preserves original (0,1),L1 sources, uses correct weights, strict energy lowering, consistent calibration-current SHA, and projected-H residuals. Review found that its first version rejected every empty same-C2 target even when a valid global frontier proved its lowering contribution zero. This is a completion blocker rather than a valid reason to request arbitrarily higher same-C2 states; it must match the main adapter's globally guarded zero semantics. The missing-angular-block and insufficient-global-window cases remain unavailable. A second gap check also needed the complete-Hilbert exception; the worker fixed this. Pinned CompOperator's concrete-vector requirement was handled by copying each source column instead of using SubArray views. A full loaded package hash and scalar generator identity check were added.

Final static current-adapter pass confirmed the guarded-empty-C2 semantics were corrected and exported explicitly as `globally_guarded_empty_C2_L`; missing angular checkpoints remain unavailable. No obvious remaining formula blocker was found. A local-smoke compatibility issue was sent to the worker: the Linux production package-tree hash should be pinned for N12 only, while N4 must still require its loaded-tree hash to equal its own checkpoint hash. Windows relative-path hashing gives a different legitimate N4 tree fingerprint.

Read-only inspection of the parent's completed `receipts/post_smoke_n4.log` and `results/smoke_post_n4` confirms the main N4 adapter reached completion. Its raw Gamma2 normalization is 0.34647130740180204 at R²=4, matching 1.385885229607208/4; its phi-phi-T14 value is 1.101456463881861, matching the prior accepted N4 reference to roundoff. This reviewer did not independently execute that run. The worker reports synthetic current tests for guarded empty-C2, open boundary and full-Hilbert exceptions; final actual-current and expanded-target runtime receipts remain parent acceptance items. Production N12 target spectra/KK/OPE results were not available during this review, so this document does not certify their completion.

For a final identification table, the global Casimir mapping of these 41 states is unambiguous in B2 Dynkin convention (a,b): C2=0:(0,0),dim1; 2:(1,0),dim5; 3:(0,2),dim10; 5:(2,0),dim14; 6:(1,2),dim35; 9:(3,0),dim30; 10:(2,2),dim81; 14:(4,0),dim55. Here lambda1=a+b/2, lambda2=b/2 and dim=(a+1)(b+1)(a+b+2)(2a+b+3)/6. This identifies representation type, not identical-irrep copy, parity, or conformal-primary status.
