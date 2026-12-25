# Initial independent review of the capped kernel and native2 build

# Independent blind review — capped polar trial

**Verdict: Conditional GO for the independent validation wave. HOLD for production submission until that gate passes.**

I found no mathematical defect in the capped variational construction, no apparent missing contribution to \(G,B,K\), and no evidence of target injection in the reviewed source. The native source, builder and binary all match their recorded SHA-256 digests.

## 1. Mathematical and implementation review

| Component | Assessment | Evidence in `orbit.cpp` |
|---|---|---|
| Fermionic transitions | Pass. Correct operator ordering, occupation checks and CAR signs, including repeated spectator sites. | 28–60 |
| Orbital wavefunctions | Pass analytically. Highest-weight recurrence, normalized lowering and even-\(r\) reflection are consistent. | 63–95 |
| Hamiltonian | Pass. Correct diagonal channel factors, both negative transfer terms and \(D=H-U I\). | 177–203, 224–244 |
| Occupation enumeration | Pass. Equal orbital sums, half filling, both charged J branches and channel-specific caps are implemented consistently. | 143–159, 204–221 |
| Analytic seeds | Pass. S, J and T follow the specified operator definitions. | 251–280 |
| Pole recurrence | Pass. Two-pass, branch-specific modified Gram–Schmidt with the prescribed stopping threshold and zero continuation. | 283–330 |
| Internal projection | Pass analytically. Doublet occupation grouping, rotation sign, beta integral and charged J factor are consistent. | 333–376 |
| Full moments | Pass analytically, including the complementary contribution. | 378–478 |
| ABI and storage | Pass static review, subject to independent runtime verification. | 482–495 |

### Full-space \(G,B,K\)

Let \(q_i\) denote the normalized polar columns, \(\mathcal R\) the appropriate orbit kernel, and \(D_*\) the weighted local insertion. The implementation evaluates

\[
G_{ij}=\langle q_i,\mathcal R q_j\rangle,\qquad
B_{ij}=\langle q_i,\mathcal R D_*q_j\rangle,
\]

\[
K_{ij}=
\langle PDq_i,\mathcal R D_*q_j\rangle+
\langle(1-P)Dq_i,\mathcal R D_*q_j\rangle.
\]

The second term is essential and is present.

- `Image` retains every reachable right-hand row, including excursions beyond the cap.
- The left internal action uses the real symmetric Hamiltonian through its CSR representation.
- Only the maximal occupied excitation layer can leave the cap in a single application. The additional `raising` loop covers precisely those transitions.
- The orbit kernel acts on the combined right-hand image, preserving cross contributions between excitation layers.

This supports a genuine full-H residual calculation. Capped iteration remains a variational approximation and supplies no general convergence guarantee.

### J and T stencils

The trace reduction is legal because the cap preserves spatial rotations. Between fixed-\(\ell\), zero-magnetic-number states, the local insertion is a polynomial in \(M_t^2\) of degree at most \(\ell\). The full left insertion in \(K\) preserves that argument.

The two-point J and three-point T stencils therefore have sufficient degree. The alternate choices have distinct interpolation abscissas within each stencil.

**Exception:** At \(N=3\), both T legs use the same nodes. Reversing accumulation order provides a rounding check only. Require the independently assembled complete orbital sum here.

The charged J kernel and the independent Casimir construction are consistent with the tangent representation. The validator must account for the initial pole normalization when checking the absolute identity involving \(-\frac25\widehat R_-\Pi_{10}\). The C++ output already uses normalized polar columns.

## 2. Implementation risks and scaling

I found no reachable uninitialized-variable read in the current source. The seed locals are explicitly initialized. Other transition outputs are consumed only following successful application. Dense rows receive value initialization, and cache hits require the complete determinant key.

The accepted \(3\le N\le16\) range is consistent with the 64-bit determinant representation, beta-table bounds, seven-seed workspace and maximum column width. The checked 32-bit row indices have sufficient combinatorial headroom for the specified caps and local stencils. Edge offsets use `size_t`.

Remaining risks are material.

- **Projected rank.** Pole reorthogonalization does not guarantee independence after internal projection. Freeze projected rank decisions, null-direction consistency and conditioning thresholds before submission.
- **Precision.** Reconstruct the high and low output components in sufficient precision. Full residuals can suffer cancellation even when the original moment entries agree closely.
- **Coverage.** The planned \(N\le6\) validator exercises the 8- and 24-column templates. \(N=12\) scalar production uses the 40-column template. Obtain separate coverage of that layout and the additional orbital modes.
- **Resources.** The documented polynomial support is plausible. Full rule enumeration, CSR storage, dense local images and rotation-block traversal remain expensive. `edges.reserve(words.size()*80)` is a reservation, not a memory bound. Target-size resource feasibility remains unverified.

## 3. Native build evidence

I independently recomputed the following digests from read-only byte streams. The shared object was never loaded.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `orbit.cpp` | 17,753 | `06bdc055782b15ecbcac0f7040bf6bd2670a74e1c78163c66aad20329912f1cb` |
| `build.py` | 5,243 | `bc3dcd10a12f3d111b02f48921cc1df8949e8f564d3fd7a75e2453c6954d3325` |
| `orbit.so` | 130,856 | `8815237fc3af96f441cc0ecd6335fcc4e428ccf45f88982bdf817600b6df0dcc` |
| `native2.json` | 915 | `bf111128e391cc431336b02c67ba60a83abf30e22afe32700084429c4b595f53` |

**All three receipt-bound artifacts match.**

The receipt identifies commit `0dd507e6df854463d7e84030ec6c120f101bb021`, GCC 11.5.0 and `x86_64-redhat-linux`. The reviewed builder performs two separate compilations and bytewise comparison. Its floating-point flags are appropriate.

I verified the local artifact and receipt consistency. The two remote build instances, compiler installation and original compiler diagnostic were unavailable for independent inspection.

One build-integrity concern remains. Python optimization can remove the builder's `assert` checks, including `assert __debug__` itself. Enforce an explicit rejection of optimized execution in the submission and verification path. Also verify POPCNT availability on the execution nodes.

## 4. Target injection and scientific integrity

**No evidence of cheating or target injection found.**

The native implementation constructs its states through analytic angular momentum coefficients, determinant occupations, contact interactions and fixed recurrence rules. I found no stored eigenvectors, fitted levels, measurement inputs, external file reads, outcome-dependent branch selection or special physical answers for particular system sizes.

The construction legitimately uses symmetry representations and analytic normalization factors. Its implementation shares mathematical and code ancestry with earlier residual kernels, so agreement between the two quadrature legs alone cannot establish independent correctness.

## 5. Required gate before production

I recommend release to production only after the independent gate verifies all of the following.

1. Separately generated explicit determinants, Hamiltonian, angular momentum, Casimir and particle-hole transformations through \(N=6\).
2. Absolute analytic seed normalization, both J charge conventions and every retained depth.
3. Every diagonal and off-diagonal entry of \(G,B,K\), using complete orbital sums and unrestricted Hamiltonian images.
4. Explicit verification of the outside-cap contribution, including comparison against directly formed full-space residuals.
5. Hermiticity, projected rank, null directions, positivity of the joint moment matrix and stable residual reconstruction.
6. Frozen tolerances, failure handling, both quadrature legs, target-width coverage and authenticated runtime artifact binding.
7. Independent sealed raw-output verification after each test wave.

**Review status:** Static source, mathematical and local artifact integrity review completed. Git access was restricted, so I relied on the dispatcher's branch verification. No files were changed, no scientific code was executed, no network or cluster operations occurred, and no physical outcomes were accessed. Numerical correctness and target-size runtime feasibility remain unverified.

Native2 is retained for provenance. The following build adds a small-shell cross-layout check and explicit non-optimized guards. Production data were not generated with native2.
