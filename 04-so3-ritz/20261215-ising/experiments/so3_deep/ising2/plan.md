# Frozen prospective Ising benchmark v2

**Decision.** Retain \(N=4,5,6\) as mandatory controls. Add \(N=7,8\) as mandatory prospective benchmarks. Require both new sizes to pass before proceeding to another physical model. Preserve v1 unchanged.

The dispatcher’s branch confirmation was used because local Git queries were unavailable. This is an independent, read-only design review. No numerical workflow or real-data validation was performed.

## 1. Model and observables

Preserve v1’s complete Hamiltonian, ordered opposite-spin convention, \(V_0=4.75,V_1=1\), transverse field \(3.16\), ascending fermionic creators, \(N\) particles in \(N\) orbitals, \(s=(N-1)/2\), and complete \(M=0\) space. No energy offset.

Use orbital \(L^2=L_-L_+\) and exterior-product spin exchange \(X\), including permutation signs. Select the first two \((L,X)=(0,+)\) roots and first roots of \((0,-),(2,+)\).

Report the nine coordinates in existing order:

\[
E_0,E_\sigma,E_\epsilon,E_T,\quad
g_i=E_i-E_0,\quad
\Delta_{\sigma,\epsilon}=3g_{\sigma,\epsilon}/g_T.
\]

## 2. Fixed trial spaces

Use v1’s \(F,D,Q\). Define \(u_j=\cos(j)\), radians, with one-based ascending occupation-word index \(j\). Let \(P_{L,X}\) be the orthogonal symmetry projector, constructed without diagonalizing \(H\).

| Sector | Projected starting columns | Width |
|---|---|---:|
| Even scalar | \(F,(D^2-N)F,u\) | 3 |
| Odd scalar | \(DF,u\) | 2 |
| Even tensor | \(QDF,u\) | 2 |

Project every column. The generic seed supplies access beyond the collective spin constructions, including additional orbital multiplicities. Do not constrain spin populations or impose an additional particle-hole parity.

Use fixed-width block power propagation with

\[
\Lambda=9.5\lfloor N^2/4\rfloor+6.32N+1,\qquad
W=I-(H+3.16NI)/\Lambda .
\]

This shift follows from positivity and the ordered-pair interaction norm bound. Start with thin QR, then apply \(P_{L,X}W\) and thin QR at every iteration, positive triangular diagonal.

- **Primary:** \(\lceil1.5\Lambda\rceil\) iterations.
- **Diagnostic:** \(\lceil2.5\Lambda\rceil\) iterations.

Retain only the current block. Never select vectors using Hamiltonian eigenvalues. Fail on relative QR rank below \(10^{-10}\), orthogonality or symmetry residual above \(10^{-9}\).

Independently count sector dimensions using \(d_{L,X}=n_{M=L,X}-n_{M=L+1,X}\) in the spin-\(x\) basis. The \(N=4\) odd scalar has dimension two and is deliberately saturated. Report every actual rank, saturation and cumulative propagated-span rank. Require strictly incomplete retained spaces at both new sizes.

## 3. Actual Monte Carlo measurement

Write \(H=A+V\), field plus interaction. Sample \(G\) and the symmetrized field insertion together, and the symmetrized interaction insertion independently. This avoids leading-order cancellation of sampling noise in invariant trial spaces.

Use every populated double-occupancy stratum, including zero. Within each, use v1’s 20% uniform and 80% equally mixed normalized row masses from all six sector-depth blocks with nonzero mass. Keep the actual 52-bit integer-grid probabilities and inverse-probability weighting.

- Seeds **1783926041, 3076419853**.
- Each seed has 128 independent blocks, each with \(2^{18}\) replacement draws per stratum per measurement stream.
- PCG64DXSM, `SeedSequence([seed,N,stratum,block,stream])`, zero-based block, streams 0 and 1.
- Share labels across sectors and depths within each stream.

Average matrices before generalized diagonalization. Preserve exact replay through integer draw counts. Require positive gaps and metric eigenvalue ratio above \(10^{-10}\) in every pooled, replica and leave-one-out solve.

## 4. Independent references and acceptance

Seal three independently generated products before comparison: MC, reference-side deterministic trial-space sums \(S\), and full symmetry-resolved ED \(E\). Reconstruct trial spaces independently using reference operators. Audit projectors, operator matrices, draws, blocks and deletions at absolute-plus-relative tolerance \(2\times10^{-9}\).

Use paired delete-one-block jackknife, retaining joint covariance across both depths and all coordinates. Set \(c=t_{127,1-0.05/450}\), \(w=c\,SE+10^{-8}\), giving approximate simultaneous Bonferroni intervals across 225 sampling, replica and depth contrasts.

Define scale \(R=g_T^{ED}\) for energies and absolute ED coordinate for gaps and ratios.

| Mandatory comparison | Acceptance for every coordinate |
|---|---|
| MC against exact trial sum | \(|MC-S|\le w,\quad w\le0.015R\) |
| Trial sum against ED | \(|S-E|\le0.020R\) primary, \(0.010R\) diagnostic |
| MC against ED | \(|MC-E|+w\le0.050R\) |

Additionally require deterministic depth change \(\le0.015R\), paired MC depth-change discrepancy within its simultaneous interval, variational upper bounds for all four deterministic energies, and nonincreasing deterministic energies with depth. Require replica agreement within \(c\) combined SE plus \(10^{-8}\), jackknife bias below half SE plus \(10^{-8}\), and \(g_T>10SE(g_T)\). Never divide by SE below \(10^{-9}\).

**No discretionary rescue.** Preserve failures, prohibit seed replacement, sample extension, depth promotion and selective reporting. Freeze sources, environment and stream manifest before execution. Use independent CPU jobs by size and sparse reference contractions.

Successful completion validates finite-sphere trial-space sampling and spectral extraction. Full-space deterministic propagation remains a substantial computational cost, and this experiment cannot establish scalable stochastic ground-state preparation.
