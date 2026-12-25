# Appendix (draft): Blind identification of primaries, descendants and three-point coefficients

*Draft for the paper; all numerical parameters are those frozen in blind_pd_pipeline v0.3.0 (config `blind_v3.json`).*

## A.1 Data, calibration and blinding protocol
We analyse exact-diagonalisation eigenstates for N = 5,…,10 orbitals in the window Δ ≤ 6.25 and angular momentum L ≤ 4.
At each N the coupling g is tuned so that F(g) = 2(E_T − E_0)/(E_J − E_0) − 3 = 0 (|F| ≤ 10⁻⁵), where J is the lowest SO(5)-adjoint L = 1 state and T the lowest singlet L = 2 state.
Energies are converted to scaling dimensions by Δ = α(E − E_0), with α = 2/(E_J − E_0).
Hence Δ_J = 2 and Δ_T = 3 are *inputs*, not results.
All selection rules, thresholds, fit models and matching rules below were fixed and the results frozen, with a SHA-256 manifest, before any comparison with published tables.
The blinding is procedural: the rules were never tuned against published labels.

## A.2 Conformal generators and the primary criterion
We use a finite-N proxy for the special conformal generator, built from two rank-1 local operators,
Λ = c₁𝒪₁ + c₂𝒪₂.
Both coefficients are fixed by the vacuum: we minimise ‖Λ|0⟩‖² subject to the normalisation |⟨∂S|Λ|S⟩| = √(2Δ_S) on the lowest non-trivial singlet S, which gives c ∝ G_vac⁻¹ a.
The two coefficients nearly cancel (c₂/c₁ = −0.893, −0.909, −0.954 at N = 6, 8, 10).
Normalising instead on ∂φ or ∂T changes the ratio by only 2 × 10⁻⁴.

The lowering part of Λ defines K. For a source state in an angular-momentum block L, we compute

  K² = Σ_{L′ ∈ {L−1, L, L+1}} (2L′+1)/(2L+1) · Kᵀ K,  with K_{ts} = Λ_{ts} θ(E_s − E_t),

using reduced matrix elements. Sources are restricted to states whose lowering images lie entirely inside the saved target windows ("guarded" states).
K² is block-diagonal in the Casimir C₂, the segment-exchange quantum number X and the parity P; the measured inter-sector coupling is ≤ 4 × 10⁻⁹.

We use the dimensionless quantity κ = K²/(2Δ). Its distribution over all eigenmodes with Δ ≤ 6.25 (pooled over N = 6–10) is bimodal: descendants cluster at κ ≈ 0.3–2, while primaries are spread over κ ≲ 10⁻². The threshold is fixed by a pre-registered rule: the centre of the least-populated log₁₀κ bin (bin width 0.25) inside [10⁻³, 10^−½]. This gives κ_thr = 0.0422.

Primary *modes* are obtained by diagonalising H inside the subspace κ ≤ κ_thr. Their projected dimensions carry an energy spread σ_Δ = α‖(H − E)q‖, which is non-zero when a primary mixes with nearby descendants at finite N.

**Non-trivial checks.**
- J, the stress tensor, φ and T all have κ = 0.
- The norm sum rule Σ_{L′}(2L′+1)/(2L+1)|P O|² = 6Δ, which follows from tr[K_μ, P_μ], approaches 1 with N for φ, T and the stress tensor: the ratio is 1.35 → 1.07, 1.17 → 1.03 and 1.17 → 1.01 from N = 5 to N = 10. For S the sum rule is not a check, since S is used in the calibration.

## A.3 Descendant families
P is the raising part of Λ. Starting from each primary mode O_l, the level-n family subspace at spin L′ is built recursively by applying P to the level-(n−1) subspace.
At each step we keep the m(n, l, L′) directions with the largest singular values, where

  m(n, l, L′) = #{ j ∈ {n, n−2, …} : |j − l| ≤ L′ ≤ j + l }

is the generic-Δ multiplicity in three dimensions. Directions with singular value ≤ 0.3 are treated as null images; this removes P|0⟩ and the divergence of conserved currents.

Additional rules and checks:
- **Parity.** η = P(−1)^L changes sign under each P_μ, so the level-n image at L′ has P′ = P₀(−1)^(L₀+n+L′). The measured sector leakage is ≤ 2 × 10⁻¹⁶.
- **Extended windows.** Where the saved block window ends below Δ = 6.25 (N5 s₀s₁ L1/L2, N6 s₀s₁ L2), we use a separately solved extended window. Its eigenvector signs are fixed by the exact reduced Hermitian conjugacy M_revᵀ = (−1)^(L′−L)√((2L′+1)/(2L+1)) M_fwd, chained through partner windows and cross-checked redundantly (relative mismatch ≤ 9 × 10⁻¹²).

Every eigenstate with Δ ≤ 6.25 receives a primary weight w_P (projection onto the primary subspace of its sector) and a descendant weight w_D (projection onto the union of family subspaces). The classification rules are:

| Class | Condition |
|---|---|
| primary | guarded, w_P ≥ 0.9 |
| descendant | w_D ≥ 0.9; parent and level recorded |
| non-primary (no / partial family coverage) | w_P ≤ 0.1, with w_D ≤ 0.3 or 0.3 < w_D < 0.9 respectively |
| mixed | otherwise |

The non-primary class contains states with a non-vanishing K image whose parent is not generated inside the window (e.g. L ≥ 5 or above the window). We do not assign a cause to these states.

## A.4 Cross-N identification and extrapolation
Within each sector (C₂, L, P), primaries at successive N are matched by a minimum-cost assignment. The cost is |Δ_N − Δ̂_N|, where Δ̂_N is the linear-in-1/N prediction from the last two points of the track.
- Matches with cost > 0.3 are refused.
- A match is flagged ambiguous if an alternative assignment costs within 0.05 of it.
- Copies of the same SO(5) multiplet in different (s_A, s_B) blocks are merged by the same procedure, with tolerance 0.02.

Extrapolations use a + b/N on N = 6–10. The quoted error is err_main = [SE² + (max window shift)²]^½ with windows N = 5–9 and 7–10. The quadratic-model difference is reported separately (model_diff), together with err_with_model = (err_main² + model_diff²)^½.

## A.5 Three-point coefficients
Reduced matrix elements of the local insertions φ (vector density Γ²), S (singlet O_S) and T (tensor Q_G) are recontracted exactly with the blind primary vectors z:

  me_φ = z·M₁x,  me_T = z·(M₁ + M₂)x,
  me_S = β₁ z·M₁x + β₂ z·M₂x − ⟨O_S⟩_vac ⟨z|x⟩, retained only if P_X P_Z = +1,

  λ_iso = c_ℓ · me / (|Z_O| · CG_iso),  c_ℓ = √((2ℓ+1)!!/ℓ!).

Here Z_O are the one-point normalisations at the same N, and CG_iso the unitary SO(5) Clebsch–Gordan coefficient. λ_iso is our primary convention, and λ_3j = √dim Z · λ_iso.

**Selection rules.**
- φ insertions require P_X P_Z = −1; S and T insertions require P_X P_Z = +1.
- Bose symmetry applies when X equals the inserted operator.

**Gauge and phase.**
- The sign of each source vector is fixed by β⟨x|O_S|x⟩ ≈ ⟨O_S⟩_vac > 0.
- For diagonal channels we set z → sign(z·x) z.
- Signed diagonal coefficients are quoted in the zonal (s₀s₀, SO(4)-singlet) component; all other channels are quoted as magnitudes.

**Validation.**
- Recontraction with the reconstructed production vectors reproduces all 14951 production matrix elements to 2 × 10⁻¹¹.
- An independent route through the half-integer segment sector agrees with the integer-sector values: median |Δλ| = 9 × 10⁻⁵ at N = 10 over 245 common channels.

## A.5b Second segment sector and extended windows
The same analysis is repeated, with identical thresholds, in two further groups of windows:
- the half-integer segment sector (s_A, s_B) = (½, ½), for N = 5–10;
- extended (1,1) windows, for N = 5–7.

In these windows the KK sources form a sub-window of a single eigensolve, so no relative signs need to be fixed. The reduced Hermitian conjugacy holds to 5 × 10⁻¹⁵.

Physical parity follows from the segment particle–hole label as P = p_seg(−1)^{N+L}. This rule agrees with the integer-sector copy of every one of 2377 common levels.

Classification consistency between the two sectors:
- 2218 of 2377 common levels receive the same class, with no primary/descendant conflicts.
- 586 of 600 primaries map onto integer-sector primaries within |ΔΔ| ≤ 0.02.

Three-point coefficients in these sectors are obtained by expanding the blind primary vectors in the stored production-mode basis. The expansion is exact when the residual weight is ≤ 10⁻⁸, and channels with residual weight > 0.05 are not reported. φφJ obtained in this way equals the value from the integer-sector route.

## A.6 Sensitivity to the judgement parameters
We varied each parameter in turn (Table X).
- Changing the generator normalisation state, or the coefficient ratio by ±1 %, changes ≤ 6 of ~300–390 level classifications per N.
- The null-image cut (0.1–0.6) changes ≤ 6.
- κ_thr/3 and 3κ_thr change 3–40 levels, mostly at N = 5–6.
- The weight gate (0.8, 0.95) moves 24–55 levels between "mixed" and P/D, but produces at most 4 direct P↔D flips.
- An instructive failure of a loose threshold is □φ. Its norm is ∝ Δ_φ(2Δ_φ − 1) ≈ 0.1, so its κ is anomalously small, and at 3κ_thr it is misclassified as a primary at every N.
- The 39 low-lying tracks covering all N are unchanged by the matching parameters (max-jump 0.15–0.5, ambiguity margin 0.02–0.1), up to at most 2 tracks.

## A.6b Normalisation ledger
Every constant entering a reported Δ or λ is tabulated per N, with its definition and source: g, E₀, α, the generator coefficients, Z_φ, Z_T, Z_S, β₁, β₂, ⟨O_S⟩_vac and κ_thr. The SO(5) CG factors are listed per (insertion, sector, rank, C₂(X), C₂(Z)), and the spin factors c_ℓ separately. This allows coefficients to be re-expressed in other conventions without recomputation.

## A.7 Limitations
- Results are finite-window estimates; no continuum certification is claimed.
- In the half-integer sector, part of the target space lies outside the stored production-mode basis; such channels carry the residual weight as a flag.
- 35′×φ→35′ (and part of 35′×T→35′) vanishes identically in the s₁s₁ component, and the s₀s₂ insertions have not been computed.
- Families of L ≥ 5 parents are not generated.
- Block-copy systematics: Δ differs by up to 0.019 between copies, and |λ| by ≤ 0.006 for 95 % of channels.
- The rules were fixed without reference to published labels, but the analysts were not cognitively blind.
