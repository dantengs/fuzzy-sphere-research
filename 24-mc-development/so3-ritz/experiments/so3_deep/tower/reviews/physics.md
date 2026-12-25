# Full energy dipole and scalar-primary identification

**Verdict — Accept as a supplementary diagnostic, with minor revisions.** The proposal meaningfully tests the primary-state interpretation. It cannot independently establish a scaling dimension or identify a conformal primary.

### Physics and implementation audit

| Issue | Assessment |
|---|---|
| Full energy dipole | Correct. `neutral.py:174–200` and `independent.py:137–160` implement algebraically equivalent five-channel and density-minus-pairing operators at \(g=1\). |
| Particle-hole symmetry | Correct raw PH selection \(+\rightarrow-\). Keep the distinction from physical parity, which includes the orbital factor. |
| \(M=0\) restriction | Sufficient. The dipole is the \(q=0\) component of a rank-one tensor. Acting on a scalar gives exclusively \((L^2,C_2,\mathrm{PH}_{raw})=(2,0,-1)\). No multiplicity correction is needed for normalized moments. |
| Energy normalization | Correct provided all energies use the same unshifted Hamiltonian convention and final improved vacuum. Both protected scales remain conditional on their operator identification. |
| Redundancy | The existing `control/tower.py` computes a truncated-reference lower bound. The proposed full-space trial-state moments provide additional information. The two quantities concern different input states and need not satisfy a direct numerical inequality. |

### Required revisions

1. **Separate state error from generator error.** With \(r_S=(H-E_S)|S\rangle\), additionally record
   \[
   \epsilon_S=\frac{\|O_1r_S\|}{2\omega\|x\|}.
   \]
   This bounds the difference between the proposed diagnostic and its commutator-based counterpart. A small eigenstate residual alone may be insufficient when the dipole response is weak.

2. **Check normalization sensitivity.** Retain the frozen missing-value threshold, but flag cases where independent implementations disagree appreciably relative to \(\|x\|\). The proposed absolute tolerance can conceal substantial errors near that threshold.

3. **Use the correct vector interface.** `Shell.dipole()` currently expects one-dimensional inputs. `Shell.differences()` lacks the required dipole-output sector. Add an explicit singlet-vector label and independently check both dipole images whenever normalization is meaningful.

4. **Avoid counting dependent evidence twice.** Both \(\eta\) values follow algebraically from \(a,b\) and the two scales. The moment identity is a consistency check. A narrow response can still contain unresolved degeneracies or mixed operators.

### Most useful next scaling-dimension test

I recommend an independently frozen **finite-size scaling test of the connected scalar transition amplitude**, using the microscopic tuning operator \(\mathcal V=-\partial_gH\). With fixed microscopic normalization and magnetic length, test the conditional prediction
\[
\frac{|\langle S|\mathcal V|0\rangle|}{R^2}
\propto R^{-\Delta_S}.
\]

This supplies information independent of protected energy-gap calibration. It requires controlled operator mixing, a nonzero primary overlap, criticality checks and a sufficiently broad radius range. The proposed small sizes alone cannot establish its asymptotic exponent.

**Review scope.** Blind, read-only source and mathematical review completed. Git access was restricted, so I relied on dispatcher branch verification. No scientific code was executed, no physical outcomes were inspected, and no raw numerical verification was performed.
