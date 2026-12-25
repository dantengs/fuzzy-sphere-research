# Independent physics pre-review of the projected recurrence

**Verdict: mathematically justified, subject to numerical and independent-replay safeguards.** The proposed method preserves the analytic trial-state interpretation and blind independence for \(N=3,\ldots,7\).

### 1. Symmetry and bounds

- **Orbital.** At half filling, maximize \(M\) by filling the highest available magnetic orbitals with four flavors each. For odd \(N\), place the remaining two particles at \(m=0\). This gives \(L_{\max}=\lfloor N^2/2\rfloor\). Total angular momentum is integral. Use nodes \(L(L+1)\), with \(L^2=L_-L_+\) on \(M=0\).
- **Internal.** The fundamental Spin(5) spinor has weights \((\pm1/2,\pm1/2)\). Combining \(2N\) spinors gives integral dominant weights \(N\ge a\ge b\ge0\). The proposed Casimir formula agrees with the generator normalization in `neutral.py` and `independent.py`. The grid is a safe superset. **Deduplicate Casimir eigenvalues before interpolation.** The target values zero and three uniquely identify the singlet and adjoint respectively.
- **Parity.** The raw targets are S \(+1\), J \(-1\), T \(+1\). The reverse-complement permutation is an involution in this neutral sector. Physical parity additionally includes the vacuum phase and \((-1)^L\).

Since \(H,L^2,C_2,P_{\rm raw}\) commute, the joint projector \(\Pi\) is orthogonal. For analytic seeds satisfying \(\Pi B=B\), one has \(\Pi H^k B=H^k B\). Consequently, exact projection preserves the original Krylov space. It supplies no spectral information. A single J seed still accesses only its cyclic subspace, so multiplet completeness requires independent verification.

### 2. Minimal robust implementation

1. Pass the channel explicitly into `ladder.krylov`. Verify normalized seed labels before filtering.
2. Scale each distinct spectral grid to \([-1,1]\). Freeze the polynomial degree-selection rule using labels alone. Use an overcomplete Chebyshev system with SVD minimum-norm solution, check full row rank, conditioning, coefficient norm and every cardinal response. Evaluate matrix-free by Clenshaw recurrence. Retain all intermediate charge sectors.
3. Orthogonalize, project PH and both Casimirs, then reorthogonalize twice before the unchanged \(10^{-11}\) SVD cutoff. Check normalized retained columns for symmetry leakage and orthogonality. Record discarded norms and projection corrections.
4. **Required audit change:** `control_replay.py:57–75` currently validates unfiltered residual singular values. Independently reconstruct the filtered recurrence using `Check.actions`, while separately preserving unfiltered full-H closure, Galerkin, residual and threshold checks. Retain basis-hash binding and existing sensitivity vetoes.

Freeze this as a separate protocol. Never tune filters against energies.

**Review scope:** Static derivation and whitelisted source inspection only. Git access was restricted, so I relied on dispatcher branch verification. No execution, writes, physical data or outcome verification occurred. Numerical stability remains unverified.
