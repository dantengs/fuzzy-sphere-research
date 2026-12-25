**APPROVED — both deterministic sign criteria hold in exact arithmetic**, conditional on successful full-rank initialization.

### 1. Operator bound and symmetry

The ordered-pair interaction kernel is
\[
K=9.5P_{N-1}+2P_{N-2},
\]
with orthogonal orbital Casimir projectors. In `trial.py`, the fixed-weight vectors \(y_{ij}=\sqrt{\binom{N-1}i\binom{N-1}j}\) and \((i-j)y_{ij}\) have respective Casimir eigenvalues \(N(N-1)\) and \((N-1)(N-2)\), by direct ladder substitution. Thus the kernel agrees with `total.py` and `reference.py`.

For the pair contraction \(B\), \(B^\dagger B=N_\uparrow N_\downarrow\). Consequently,
\[
0\le V\le9.5\lfloor N^2/4\rfloor I,\qquad
\|A\|\le3.16N.
\]
Hence \(0\le H+3.16NI\le(\Lambda-1)I\), giving
\[
\Lambda^{-1}I\le W\le I.
\]

The Casimir interaction is rotationally invariant and unchanged by exchanging pair factors. Fermionic exchange signs cancel between contraction and adjoint. The field commutes with orbital rotations and global spin exchange. Therefore \(H,W\) commute with every prescribed sector projector.

### 2. Propagation and min–max

Within each sector, \(W\) is positive definite and invertible. Exact thin QR with positive diagonal preserves the column space, including when performed in orthonormal sector coordinates. Thus
\[
S_t=W^tS_0
\]
has constant dimension.

For any nonzero vector with normalized spectral weights \(p_i\), energies \(e_i\), and \(w_i=1-(e_i+3.16N)/\Lambda\),
\[
R(Wx)-R(x)=
\frac{\operatorname{Cov}_p(e,w^2)}
{\mathbb E_p[w^2]}\le0,
\]
because \(w^2\) decreases strictly with energy. Equality holds precisely for support within one eigenspace.

Invertibility maps the \(k\)-dimensional subspaces of \(S_t\) bijectively onto those of \(S_{t+1}\). Applying Courant–Fischer therefore gives
\[
E_k\le\theta_k(S_{\lceil2.5\Lambda\rceil})
\le\theta_k(S_{\lceil1.5\Lambda\rceil}).
\]

This covers \(k=1,2\) in the even scalar sector and \(k=1\) in both remaining sectors, counting multiplicities, for arbitrary admissible dimensions.

Both inequalities are non-strict. Invariant retained spaces give constant roots. Saturated sectors reproduce the complete sector spectrum exactly.

### 3. Limitations

Floating-point projection, QR, contractions and eigensolutions can perturb either sign near equality. Residual thresholds provide no rigorous sign certification. The proof neither guarantees initialization acceptance nor extends to sampled energies, gaps or ratios.

No criterion changes recommended. Dispatcher branch confirmation was used. No execution or real-data validation was performed.
