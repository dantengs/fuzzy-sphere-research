# N8 factorized L² review

**Date:** 2026-09-20  
**Status:** independent mathematical and static implementation review; no Julia run or test was performed by this reviewer. The controller reports the frozen first-round witness SHA256 as `86121c14abc1aa73bf4920477f1ffe2e35bc3a4a689c98aa1cf3c5a0cbc7e438` and has submitted cluster-example test job 2583 for targeted `N≤4` validation; that result is pending.

The N=8 raw `q00, M=0` space has approximately 2,594,212 basis states, so constructing each retained state's full raw lift is impractical. A factorized bound can avoid that lift, but only if its local measurements compose into operator-norm bounds on the complete exact-L coordinate space. The implementation now contains the corresponding full-sector estimate; this review separates the conditional algebra from numerical evidence and remaining integration requirements.

## Residual bound

Let `T0` and `T1` map one complete exact-L coordinate space into the raw Fock `M=0` and `M=1` spaces, with a shared channel and multiplicity-column convention. Let `A+ : M=0 → M=1` and `A− : M=1 → M=0` be the raw ladder actions, and set `ell = two_L/2`, `alpha = sqrt(ell*(ell+1))`. Define operator-norm bounds

```text
epsilon_iso = ||T0' T0 - I|| < 1
delta_plus  = ||A+ T0 - alpha T1||
delta_minus = ||A- T1 - alpha T0||.
```

For every nonzero coordinate vector `v`,

```text
A- A+ T0 v - alpha^2 T0 v
  = A- (A+ T0 - alpha T1) v + alpha (A- T1 - alpha T0) v,
||T0 v|| >= sqrt(1-epsilon_iso) ||v||,
```

so the normalized raw `M=0` L² residual is at most

```text
(||A-|| * delta_plus + alpha * delta_minus) / sqrt(1-epsilon_iso).
```

This is the correct algebraic bound because at `M=0`, `L² = A−A+`. The `||A−||` factor must bound the complete raw `M=1 → M=0` sector that can receive `A+T0`, including any component leaked outside the intended L multiplet. A norm restricted only to the target-L part would omit that leakage. For `L=0`, use a separate branch with `T1=0` and bound `||A+T0||`; do not rely on an undefined `M=1` copy. The doubled-spin convention matters: `alpha` uses physical `ell=two_L/2`.

## Conditions for a valid factorization

The source construction factors a channel map into one-tower leaf states, three Clebsch–Gordan coupling stages, and the four-flavor signed permutation. In `tower.jl`, `leaf_product_global` maps local modes `(f,k)` to global modes `4k+f` in flavor order `(0,2,1,3)` and supplies the parity of the reordering. This is a bijection of occupation bases with signs `±1`, hence a unitary permutation. The N-independent sign identity follows by viewing this as the induced action of a one-particle mode permutation on the fermionic exterior algebra: it maps each creator to its permuted creator, so it conjugates any even local bilinear `c†_{f,k+1} c_{f,k}` to `c†_{4(k+1)+f} c_{4k+f}`. Equivalently, the inversion-phase ratio for source and target masks cancels the global intermediate-mode parity for arbitrary spectator occupations. The implementation now includes exhaustive all-mask/spectator-bilinear tests for `N=2:4`; those tests are still awaiting job 2583, and no N=8 runtime result is asserted.

For each one-tower occupancy `n` that occurs in the sector, each magnetic block `M`, and all leaf spins `J`, combine the columns into one matrix `U(n,M)`. Its full Gram matrix must satisfy `||U' U-I||` bounds, including cross-J blocks, and its column count must equal the raw `(n,M)` block dimension. Check the raw-bit `a+` action against the same highest-weight columns lowered to `M+2`, and check the adjoint/lowering relation. The shared highest-weight column gauge in `highest_weights`/`leaf_states` is useful: independently rotating or reordering the multiplicity columns at `M=0` and `M=1` would invalidate the `delta` comparisons.

For every pair `(j1,j2)` used at each tree level and every allowed total magnetic value `M`, include **all** allowed coupled spins `J`. The magnetic-product-to-coupled matrix must have a full Gram check, not only a separate norm check for each J. Its raising and lowering intertwining residuals must be measured in the full magnetic-product codomain. Projecting those residuals back onto matching J would miss numerical cross-J leakage. The four-leaf `treecg` construction has three such stages: `(J1,J3)→J13`, `(J2,J4)→J24`, and `(J13,J24)→L`. The outer-stage check must retain the full `(m13,m24)` product basis so it includes leakage into other total-J sectors and cross-`(J13,J24)` terms.

The actual exact-L channel list must cover every occupancy tuple, leaf-spin tuple, and allowed intermediate-spin pair used by the retained sector. If the certificate uses per-channel maxima, prove that both the domain blocks and the corresponding raw images are orthogonal for the relevant Gram or residual operator. Local leaf and complete CG Gram checks can establish this orthogonality in exact arithmetic; it must be included in the finite-precision composition bound. If orthogonality is not established, assemble or conservatively bound the cross-channel block operator instead of taking a maximum.

Tensor and composition errors cannot be combined by simply taking the largest local error. For leaf Gram defects `epsilon_f`, a safe product bound is

```text
||G1 ⊗ ... ⊗ G4 - I|| <= product_f (1+epsilon_f) - 1.
```

For an isometry-like factor `Y` and a coupling factor `C`, one useful recurrence is `epsilon_(Y*C) <= epsilon_C + ||C||^2 * epsilon_Y`; apply it at every composition stage, including all norms of intermediate factors. Since the total ladder is the sum of four flavor-local generators, its product-state defect is bounded by the sum of the four local defects, each multiplied by the norms of the other leaf factors, followed by the CG composition error. A max over flavors is not justified unless a separate orthogonality argument proves it. The same norm propagation must bound `T1` and all intermediate maps used to form `delta_plus` and `delta_minus`.

Finally, direct-sum maxima are valid only over mutually orthogonal blocks preserved by the relevant map. For the present construction this requires accounting for occupancy, magnetic, leaf-spin, and intermediate-spin labels at the correct stage. The pair tests must include all `(M,j1,j2)` blocks appearing in both inner couplings and the outer coupling; the four-channel enumeration must not silently omit an allowed `J13` or `J24` combination.

## Numerical and release scope

The source uses `Float64` SVD-derived leaf columns and floating CG coefficients. `opnorm`, Gram products, residual products, and a fixed `512eps` padding are useful numerical estimates, but are not rigorous upper bounds by themselves. A strict certificate needs outward-rounded/interval calculations or a derived roundoff envelope that covers coefficient evaluation, SVD basis error, matrix products, accumulation, and the final norm estimate. Without that, report the result as a numerical factorized gate with a stated tolerance and margin, not as a formal proof.

An operator-norm bound over the complete channel coordinate space applies uniformly to every vector in that space, and therefore to every retained eigenvector embedded there. That conclusion is limited to the exact `(N,q1,q2,L)` sector and embedding actually covered. Other charge sectors or L values need their own coverage. Passing this L² gate alone does not establish complete physical acceptance.

## Current implementation audit and evidence classes

**Algebraically supported, conditional on the measured factor matrices:** the implementation checks a complete one-tower occupation partition against a separate mask enumerator, then verifies each all-J leaf Gram block and its bit-level ladder intertwining residual. It checks channel multiplicities against those leaf bundles. For each pair `(j1,j2,M)`, the CG matrix contains every allowed J and is square; Gram and raising/lowering residuals are taken in the complete magnetic-product rows. This applies to both inner couplings and the outer `(J13,J24)` coupling, so cross-J leakage is included. The composition formulas in `measure_factorized_l2_witness` match the standard tensor-product and composition norm bounds; direct-sum maxima are taken over labels preserved by the corresponding factor. The `L=0` branch removes the absent target multiplet and keeps the `A+T0` defect. The crude ladder norm `N²` is safe on the fixed `2N`-particle sector: a one-particle orbital has `j=(N−1)/2` and `||j−||≤N/2`, while the norm of its second-quantized sum is at most particle count times one-particle norm, `2N·N/2=N²`.

This establishes the mathematics of the proposed replacement **if** the reported finite-precision defects upper-bound their exact counterparts and the actual production states lie in the covered `BlockLazySector`. The function is intentionally a sector-wide estimate: `x` is checked for length/finiteness and supplies a norm reference, but does not enter the factor defects. Thus a successful bound is uniform for every vector in that complete sector; it is not a measured residual for the particular `x` passed. A physical acceptance runner must bind the report to the actual `(N,q1,q2,L)`, channel inventory, code/environment identity, and any compact-to-full coordinate embedding. The shape check alone does not establish that binding, though it is not a gap in the uniform operator-norm theorem.

**Numerical estimate, not a strict certificate:** the implementation uses `Float64` CG coefficients, SVD/operator norms, Gram/residual products, a `512eps` pad, and a final `1e-10` roundoff margin. None is outward-rounded, so neither `:estimate_within_tolerance` nor a sub-threshold estimate proves a rigorous upper bound. The margin is an engineering allowance, not a derived forward-error bound. The report hashes the witness source itself plus tower, channel, block, angular-binding, and angular-momentum sources. A recorded cluster-example result should also include the Julia version and active Project/Manifest hashes.

**Remaining unproved for N=8 release:** no cluster execution or N=8 factor report has been reviewed here, and the targeted `N≤4` tests are pending. The independent mask partition now covers all `2^N` single-flavor masks when the function runs, but `_expected_channel_keys` still obtains candidate spin labels from production `multiplets`; the all-J leaf span/ladder checks and per-channel multiplicity check mitigate this dependency, but it is not a separately implemented channel decomposition. The factorized function is not yet wired into an N=8 physical acceptance report in the inspected call graph. Since `x` is shape-only, a later runner must state clearly that its result is a uniform bound over each complete sector, rather than imply per-state raw action measurements. Strict replacement of raw action would require certified rounding; under the present implementation it can only be considered a numerical full-sector gate.

**Static work estimate (not a runtime measurement):** independent enumeration of the 256 N=8 one-tower masks and the current source's counter formulas predicts the largest q00 sector at L=12 needs about 5,970,295 CG entries against the 10,000,000 default; q11 peaks near 5,197,711. The q00 channel-key maximum is about 150,739 at L=7 against 250,000; leaf matrix entries are about 1,064 against 2,000,000; the largest q00 CG action-candidate count is about 179,496, plus 1,792 local candidates, against 2,000,000. These counts suggest no default admission-limit blocker, but do not predict wall time or RSS. The `max_cg_entries` counter is a work/allocation guard, not a complete peak-memory proof: the residual products and BLAS temporaries are not all separately charged. Several million cached CG evaluations still need a cluster timing/RSS sample.

## Minimum independent cluster-example validation

1. Complete job 2583 and inspect its outputs for the exhaustive `N=2:4` mode-map/bilinear tests, raw Fock lift and `A−A+` oracle comparison, factor-bound domination, broken-map rejection, and budget fail-closed behavior. Preserve the exact witness/dependency hashes, Julia version, Project/Manifest hashes, test log, and exit status.
2. Run one N=8 resource pilot at q00 `L=12` (largest estimated CG-entry count) and one at `L=7` (largest estimated channel-key count). Record elapsed time, peak RSS, channel/CG/action counters, all per-layer defects, final isometry estimate, residual estimate, and source/environment hashes. This is a resource and wiring check, not coverage for other L values.
3. Before using the gate for every retained N=8 state, run the factorized estimate once for every actual `(N,q1,q2,L)` sector in the retained-state inventory. The estimate is uniform over the full sector, so it need not raw-lift every eigenvector; the runner must show each retained compact vector embeds into the matching full channel sector and distinguish the sector-wide bound from state-specific measurements. Keep the independent raw-action path for at least one feasible N=8 sentinel vector if its memory/action budget is admitted; otherwise say explicitly that N=8 evidence is factorized-only and rely on the small-N raw oracle solely as implementation validation.

Passing these checks would support a reproducible **numerical** factorized gate for the covered sectors, not an interval proof and not full physical acceptance. Any runtime failure, incomplete sector inventory, embedding mismatch, or bound too close to tolerance remains a blocker.

## q11 legacy-vector Gram failure: conditional repair boundary

The legacy source `dqcp_k_projection.jl` implements `diagonalize_sector` by calling `GetEigensystem` and then measuring H, L², and C² one vector at a time; it does not check or repair cross-vector orthogonality. The q11 exporter separately forms the complete state Gram matrix and rejects a sector when its maximum absolute entrywise deviation exceeds the unchanged `1e-8` threshold. The main controller reports that job 2580 solved the first 40-state sector with H relative residual `1.220e-10`, but the Gram defect was `0.0065845318750887595`; this is a failure, not evidence that the vectors are otherwise a valid orthogonal multiplet.

The controller reports that read-only job 2581 found every overlap above `1e-8` inside a common joint-degenerate group: states `(7,8)` at `E=18.0832975086657`, `ell=0`, `C2=14` (energy gap `1.7e-13`); `(20,21,22)` at `E=19.621553219175`, `ell=2`, `C2=10` (spread below `1.6e-13`); and `(30,31)` at `E=20.2141245059108`, `ell=2`, `C2=10` (gap `1.3e-13`). The reported Gram eigenvalues range from `0.9968208` to `1.0041381`, so this first sector has no rank loss. The diagnostic does not modify vectors or thresholds; the exporter rejection remains valid. Reported paths are `review/n8_central_20260920/q11_gram_diagnostic.jl`, `review/n8_central_20260920/q11_gram_diagnostic.sbatch`, and `runs/q11-gram-diagnostic-20260920/q11-gram-2581.out`.

If the diagnostic shows that the offending overlaps lie wholly within common `(E,L²,C²)` eigenspace clusters, an adapter may orthogonalize only within those clusters. Keep the frozen legacy model source unchanged and keep the `1e-8` Gram gate. Use a rank-revealing SVD/polar method; record singular values and fail/recompute if a cluster is rank deficient or too ill-conditioned to support its requested multiplicity. Do not silently drop columns or manufacture missing independent states. Any near-degenerate but distinct energies make arbitrary orthogonalization unsafe: re-diagonalize the compressed H on the corrected span to recover Ritz eigenstates, then remeasure the full H/L²/C² action residuals, norms, labels, and complete Gram. If the corrected span is not invariant enough for these residual checks, fail rather than mix unlike states. A defect between different L² or C² labels cannot be repaired by within-label orthogonalization.

The 40-state cutoff still needs a boundary check. Oversample until the full target-boundary degeneracy cluster is present and retain guard states, or fail closed if that cluster cannot be resolved; fixing the Gram of a truncated set alone does not establish a complete spectral window. A derived export would need its own version/hash, input hashes, clustering tolerances, cluster ranks/condition data, pre/post Gram, and postprocessed H/L²/C² residuals, with source provenance distinct from postprocessing provenance. The controller has paused that postprocessing change; the original Gram rejection and threshold remain in force. The 2581 evidence supports within-cluster orthogonalization as a possible later repair for the diagnosed first-sector defect, but it is not an applied repair or a q11 pass, and does not establish the boundary window or remaining-sector status.

The audited L² source paths were `models/SO5DQCP/src/tower.jl` (`blocks`, `highest_weights`, `leaf_states`, `leaf_product_global`), `models/SO5DQCP/src/channels.jl` (`FourChannel`, `four_channels`), `models/SO5DQCP/src/symmetry.jl` (`treecg`), `packages/FuzzySphereCore/src/angular_momentum.jl` (`cg`), and `experiments/n8_l2_witness.jl` (raw lift/ladder and factorized code). The first-round factorized composition has received a static review; its cluster output remains unreviewed and no N=8 L² pass is asserted here.
