# Prelaunch source review of the uncompressed cap scan

**Verdict — No definite mathematical blocker found. Resource readiness and independent normalization verification remain open.**

### Blockers for sign-off

- **Memory and Slurm.** [Sparse operator construction](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/capped/explicit.py#L98) temporarily retains incidence maps, sparse products and replacement matrices. [Projection](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/sweep.py#L590) retains full dense frames despite blocking. The address-space guard constrains allocation but cannot guarantee sufficient partition memory or prevent a Slurm OOM kill. Partition suitability remains unverified.
- **Independent validation.** The [neutral anchor](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/boundary/sweep.py#L202) reuses the projector under review. The stress sector has no independent absolute anchor. An accidentally vanishing projected stress frame could satisfy every homogeneous consistency check.

### Mathematical and implementation review

| Area | Assessment |
|---|---|
| Casimir | Analytic root set and Chebyshev construction are consistent. The charged lower-root cancellation deserves numerical scrutiny. |
| Normalization | Current ladder conversion, Gram prefactor, shifted Hamiltonian and boundary decomposition agree algebraically. |
| Parity | Correctly checked after restoring neutral coordinates. |
| Integer overflow | No evident determinant-word overflow. Sparse intermediate index capacity deserves explicit verification. |
| SciPy | No obvious incompatible API usage. Extended-precision sparse arithmetic remains runtime-unverified. |
| Numerical stability | Add normwise projector residuals and independent checks of near-deflated directions. |
| Cheating | No Hamiltonian eigensolver, stored spectrum, eigenstate input or result-dependent selection found on the active call path. |

**Recommendation.** Pin the intended `capped/explicit.py` during staging because another module shares its filename. Independently verify stress normalization, lowered-current contractions, sparse allocation headroom and archive precision before accepting the validator as conclusive.

**Blind confirmation.** Read-only source review completed without physical outputs, historical reports, code execution, tests, network access or modifications. Git access was unavailable, so revision verification relies on the dispatcher. Raw outcomes remain unverified.

## Action taken before first launch

The sweep now checks a normwise Casimir defect in every block, sparse index capacity, a nonzero first projected pole and the absolute stress seed norm from the trace of its orbital weights. Every anchor also has to agree with both separately implemented rotation stencils element by element. All three caps share that first pole. The sweep uses the hash-pinned helpers from experiments/so3_deep/capped. The normal partition reports mixed nodes of at least 253089 MiB and wall limit of seven days. The N=8 sweep uses separate jobs per sector, each with 92 GiB of scheduled memory and the 88 GiB virtual-memory guard. Execution and measured peak checks remain necessary, especially for sparse products.
