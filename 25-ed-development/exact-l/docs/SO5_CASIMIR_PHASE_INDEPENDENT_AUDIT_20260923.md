# SO(5) Casimir phase audit (2026-09-23)

## Established evidence

- The pinned, unmodified two-segment example gives a real symmetric Hamiltonian and Casimir at `nm=4`, `(sA,sB,L)=(0,0,0)`, dimension 12, yet the relative Frobenius commutator is `0.04331655589934464`; its alleged Casimir has eigenvalues `-6` and `-1`, and the ground-state Casimir eigenvector residual is about `0.664`. The direct diagnostic is `Zhou_v0.0.1/results/g_scan_diagnostics/original-c2-2841.out` in the `ZhouGScan_v0.0.1` worktree. More Lanczos iterations or more eigenstates cannot fix this operator-level defect.
- A separate pinned four-flavor Fock calculation at `nm=4`, fixed `Ne=8,Lz=0`, dimension 2194, finds that `GetDenIntTerms(4,4)-0.9437*GetPairIntTerms(4,4,A)` commutes with `GetC2Terms(4,4,:Sp)` after permutation of flavors 2 and 3: three random-vector relative action residuals are `4.61–4.89e-16`. Thus the direct Fock Hamiltonian and built-in Sp Casimir are compatible. This does **not yet** establish that the segmented Hamiltonian equals the direct Fock Hamiltonian.
- A one-coefficient diagnostic (Job 2848) changes the sample's cross-density Casimir coefficient from `-0.5` to `+0.5` at `nm=4`, leaving all other terms unchanged. Relative commutators become `3.316e-16`, `1.439e-16`, and `2.584e-16` in `(sA,sB,L)=(0,0,0),(0,1,1),(0,0,2)` respectively. The corrected Casimir spectra include nonnegative sequences `0,2,5,9,14` (`L=0`), `3,6,10` (`L=1`), and `0,2,5,9` (`L=2`), up to roundoff and multiplicity. The lowest `L=0` state has `C2≈0` with residual about `1e-14`, the lowest `L=1` state has `C2=3`, and the second-lowest `L=2` state at `E=11.258669` has `C2≈0`. This is a direct N=4 confirmation of the sign repair, not yet an N=10 validation.
- A stronger term-level check (Job 2849) expands each `CoupleDecomp` with its CG coefficients into four-flavor Fock terms. In the same `nm=4,Ne=8,Lz=0` Fock space (dimension 2194), three random complex-vector actions compare as follows: segmented versus four-flavor `H`, relative error `5.21e-16`; original segmented versus true Sp `C2`, `0.61–0.64`; repaired segmented versus true Sp `C2`, `1.26–1.31e-15`. This establishes N=4 Hamiltonian provenance and isolates the fault to the original Casimir cross-density sign.
- Parity controls (Jobs 2851–2853) agree with the formula. At odd `nm=3,5`, original and parity-aware Casimir actions differ only `1e-16–2e-16`, and sampled original commutator-action residuals are `2e-16–8e-16`. At even `nm=6`, original `(0,0,0),(0,1,1),(0,0,2)` commutator-action residuals are `0.0538079,0.0244894,0.0305074`; the parity-aware results are `7.972e-16,6.775e-16,8.590e-16`, with minimum Casimir eigenvalue at least `-2.04e-14`. `nm=7` and production `nm=10` have not yet been checked.

## Source and phase derivation

The sample creates the segment density modes with `GetDensityMod(nm,2,I)` and uses a constant `-0.5` for every cross-segment density rank in its Casimir (`Zhou_v0.0.1/scripts/run_so5_n10_original.jl:26-41`). `GetElectronMod` uses `(1im)^m2`, where `m2=2m`, for the annihilation tensor (`upstream/FuzzifiED.jl/src/models/ang_modes.jl:241-247`); `GetDensityMod` couples its adjoint and annihilation tensor with Clebsch–Gordan coefficients (`ang_modes.jl:145-169,292-299`). For `s=(nm-1)/2`, the scalar component is therefore

\[
n_{00}=\sum_m \frac{(-1)^{s-m}}{\sqrt{nm}}i^{-2m}c_m^\dagger c_m
      =\frac{i^{-2s}}{\sqrt{nm}}\widehat N.
\]

The built-in Sp Casimir has a `+1/4` flavor-exchange term and a `-1/4` symplectic-contraction term (`upstream/FuzzifiED.jl/src/models/opterms.jl:315-333`). Expanding its exchange term across the two doublets and normal ordering gives the cross-density operator `-1/2 Σ_{mn} ρA(m,n)ρB(n,m)` and a `+N/2` one-body term. The latter is present in `tms_c2_sg` (`run_so5_n10_original.jl:37`). The cross-density scalar part is `-N_A N_B/(2nm)`.

Two segment density tensors carry the common phase square `i^(-4s)=(-1)^(nm-1)`. For even `nm` this is `-1`. In particular, at `nm=4`, `n_{00}=i N/2`: the sample's `-0.5` rank-zero cross term produces `+N_A N_B/8`, while the direct Sp(2) Casimir requires `-N_A N_B/8`. The rank-zero sign defect follows directly from source and the CG identity. Every density rank inherits the same overall phase, so the *candidate* all-rank correction is

\[
V_J^{\rm cross\ density}=-\tfrac12(-1)^{nm-1},\quad J=0,\ldots,nm-1.
\]

This is `+0.5` at `nm=4,6,10` and remains `-0.5` at `nm=7`. The pair-transfer factor has one `Delta` and one `Delta†`, so its global phase cancels; retain its `-1` coefficients. The Hamiltonian density term goes through `RecoupleAngMom`, which contains a separate `(1im)^(-2l)` factor (`upstream/FuzzifiED.jl/src/so3lver/core/couple_decomp.jl:121-130`), unlike the hard-coded Casimir density dictionary. This is a candidate explanation of why that Hamiltonian term avoids the same sign error, not a proof of segmented/full-Fock equality.

## Minimal patch and required acceptance

Change only the sample's Casimir cross-density dictionary to the parity-aware coefficient above; do not alter the physical Hamiltonian, pairing channels, segment basis, or generic library functions. N=4 supports this change. Before accepting it for production N=10:

1. At `nm=4`, the three previously failing blocks now pass the commutator and sampled eigenstate checks. The CG-expanded, four-flavor Fock term-level comparison of both `H` and corrected `C2` also passes. This gate is complete.
2. The `nm=6` even case and `nm=3,5` odd controls pass sampled segmented commutator and positivity checks. A direct four-flavor Fock comparison at `nm=6` and an `nm=7` odd control would strengthen parity coverage but are not yet complete. Small two-particle sectors suffice for those checks; no half-filled N=7 space is required.
3. At `nm=10`, first test the same two-particle identity, then build at least the actual target `L=2,(sA,sB)=(0,0)` half-filled block and measure `C2` positivity, `||[H,C2]||` on several deterministic vectors, and `||C2 psi-c psi||` for converged states. Do not infer this result from `nm=4` alone. Preserve per-block energies, Casimir labels, residuals, and completed checkpoints before re-running the 18-block production job.

The parity formula is established analytically for the rank-zero sign and supported by N=3,4,5,6 segmented tests; the N=4 all-rank operator also agrees with the direct four-flavor Fock Casimir. Its N=10 production behavior awaits a separate check. Separately, the sample comment `SU(2)×SU(2) ⊃ SO(5)` reverses the containment; the subgroup is inside `Sp(2)≃Spin(5)`. This is a documentation defect, not the operator-level failure.
