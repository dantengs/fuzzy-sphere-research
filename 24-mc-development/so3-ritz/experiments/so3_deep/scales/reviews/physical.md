# Independent physical review of the protected channels

## Disposition — Conditional pass

The mathematical construction and implementation are consistent with the specified J and T operators. I found no blocking sign, normalization, or missing-moment error. I recommend resolving the following verification weaknesses before freezing the production protocol.

### Findings and corrections

| Priority | Finding | Recommended correction |
|---|---|---|
| High | The two trace reconstructions are partially redundant. For J at N=4, both quadratures reduce to the shared central node of the two grids. For T at N=3, the second grid reflects the first. | Explicitly check the unused polynomial information for J and reflection symmetry for T. Retain the independent explicit-shell comparison. |
| High | The raw single-contact \(K_t\) need not be symmetric or positive semidefinite. | Apply Hermiticity, joint Gram positivity and full Hankel identities to reconstructed matrices. Check only valid component identities before reconstruction. |
| Medium | Both stream implementations share the same rotation kernel, contact compiler and fourth-moment construction. A common error in \(\mu_4\) could survive both reconstructions and all lower-moment comparisons. | Require an independently implemented fourth-moment contraction for stronger large-N certification. Explicitly document the existing coverage limitation. |
| Medium | Long-double accumulation is converted to binary64 before weighted reconstruction. Endpoint extrapolation can amplify rounding and cancellation. | Retain extended-precision component values, record effective mantissa precision and propagate component errors through the absolute interpolation weights. |
| Low | The explicit symmetry checks can accept a nonfinite residual because a comparison against NaN evaluates false. | Require finite residuals and finite norms explicitly in `scale_worker.py:58–61`. |

### Independent mathematical review

**J charge and normalization — pass.** In `scale_norm.cpp:6–40,69–80`, the `0x99` mask correctly selects flavors 0 and 1 in ordering 0231. The two flips carry charges −1 and +1 respectively, with positive local CAR amplitudes. The contact Hamiltonian preserves their charge sectors. The parallel generator contributes the charge product, while the three transverse generators contribute the angular factor. The resulting normalization is correctly \(1/10\), with no additional factor from the two flips.

**T quadrupole — pass.** The seed in `scale_norm.cpp:81–91` uses the correct normalized traceless quadrupole and positive pairing-transfer sign. The diagonal contribution vanishes by tracelessness, and the particle-hole commutator vanishes on the initial shell. Subsequent applications retain the complete Hamiltonian.

**Angular integration — pass.** For compatible determinants, the rotation contributes the signed monomial \(y^{m-h}(1-y)^h\). Integrating against the normalized measure gives

\[
6\,\mathrm B(m-h+2,h+2),
\qquad
\langle 2y-1\rangle=\frac{m-2h}{m+4}.
\]

Both the beta table in `scalar_norm.cpp:184–214` and the current-specific multiplier implement these expressions correctly.

**Complete moments — pass.** `scale_norm.cpp:93–163` forms both initial columns using the full \(D\). The outer contraction computes

\[
B_{t,ij}=\langle u_i|d_t|u_j\rangle,\qquad
K_{t,ij}=\langle Du_i|d_t|u_j\rangle .
\]

Consequently, summing over contacts recovers the full fourth moment, including components outside the two-column trial space. A useful component-level identity is \(K_{t,0j}=B_{t,1j}\).

**Polynomial trace — pass.** The opened contact lives in the spin-\(N-1\) orbital space. Equal external angular momentum and zero magnetic quantum number restrict contributions to even tensor ranks through \(2\ell\). The resulting polynomial in \(M_t^2\) has degree at most \(\ell\). The prescribed nodes are distinct within each reconstruction, and the single-contact substitution is valid on the specified outer insertion.

### Review boundary

I independently inspected the requested sources, the explicit neutral-shell implementation, and the relevant mathematical definitions. The reviewed primary files remained unchanged during inspection. Git queries were restricted, so I relied on the dispatcher’s authorized branch verification.

No scientific code was executed. No physical data, sealed outcomes or historical result files were examined. No files were modified. **Raw-outcome verification remains pending because this is a preflight review and no job has run.**

Before application, raw components gained high and low parts with an exact recombination check. Both interpolation grids are checked node by node. The finite neutral controls include direct symmetry residuals and an explicit finiteness check. No claim of two independent fourth-moment implementations above the explicit size limit is made.
