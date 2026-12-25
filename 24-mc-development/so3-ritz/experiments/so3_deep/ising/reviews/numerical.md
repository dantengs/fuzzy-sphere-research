## Independent blind review — Ising benchmark

**Decision: CLEARED for the proposed small-system blind launch**, subject to the existing technical freeze and sealing requirements.

### Scientific and numerical assessment

| Component | Finding |
|---|---|
| Hamiltonian | Pass. The normalized binomial vectors and their antisymmetric partners implement the two specified CG projectors. Interaction normalization, ordered spin pairs, transverse field and fermionic operator ordering are consistent. |
| Symmetries | Pass. The reference constructs orbital raising operators and fermionic exchange signs explicitly. Joint-sector multiplicities, commutators and eigenvector residuals provide complementary checks. |
| Basis and levels | Pass. Both implementations use ascending interleaved Fock words. Reference selection preserves multiplicities and the requested energy ordering. |
| Trial construction | Pass. The analytical seeds have the prescribed symmetry assignments. Two-pass orthogonalization, fixed depths and the breakdown threshold are consistent with the plan. |
| Sampling | Pass. All occupied strata are included. The estimator uses actual quantized probabilities, appropriate inverse-probability weighting and symmetric Hamiltonian insertions. |
| Paired statistics | Pass. Common block deletions propagate through the generalized eigensolves, gaps and ratios. Jackknife covariance, bias and independent-repeat diagnostics use consistent normalization. |
| Independent validation | Pass with qualifications. The verifier reconstructs random draws, block matrices, generalized roots, deletions and deterministic trial-space sums through separate arithmetic paths. |

### Qualifications

- **Krylov closure.** `ischeck.py:63–73` checks premature termination and successive directions. Reaching the depth cap establishes neither invariant-subspace closure nor convergence.
- **Reference independence.** `reference.py` uses independent Casimir projectors and exterior contractions. `ischeck.py` validates trial quantities against these matrices but does not independently reconstruct the complete ED spectrum. The reference's internal multiplicity and residual checks therefore remain important.
- **Statistical verification.** `ischeck.py:136–146` reconstructs the full covariance from archived deletion values after independently checking those values. Independent standard errors receive an additional check. This supports arithmetic consistency without establishing frequentist coverage.
- The finite-size ε and T assignments remain candidates. The benchmark cannot establish primary identification or validate unrelated model-specific contraction kernels.

### Blind integrity

I found no hard-coded target energies, reference eigenvectors, outcome-dependent tuning or reference-to-trial data path in the inspected sources. The planned producer snapshots are separate, with cross-reading confined to subsequent verification.

**No scientific launch blocker identified.** This was a prospective, read-only static review. No numerical workflow, tests, decryption, historical-result access or filesystem changes were performed. Branch confirmation relied on the dispatcher because local Git access was unavailable. Runtime behavior and real-data correctness remain unverified.

## Additional comparison

The fully independent post-test replay will also check all four reference eigenvalues with a symmetry penalty on the unreduced M=0 trial matrix. This is a reference-side check only and does not change the trial, sampling or acceptance rules.
