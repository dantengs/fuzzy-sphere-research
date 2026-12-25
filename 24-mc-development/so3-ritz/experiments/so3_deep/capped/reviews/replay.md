# Independent review of proposed numerical replay

**Conditional GO for the first small blinded validation.** I found no definite launch blocker or high/low reconstruction error in the reviewed source.

- **Schema and precision pass.** Native and explicit fields match their readers. Coefficients, shifted energies and signed residuals preserve both components. The replay reproduces the producer’s contraction order.
- **Eigenvalue verification passes static review.** The independent generalized eigensolve checks the retained roots, normalization, orthogonality and residuals. It shares the production metric projector, limiting independence near rank cutoffs.
- **Flag logic is consistent within each study.** Missing roots, negative variances, nesting and invalid gaps are handled consistently.

**Two remaining integrity concerns**

1. `cap_audit.py:100–132` generates cross-leg sensitivity flags after independent reconstruction. `proof.py:88–94` authenticates their digest without independently recomputing them. Require that check during the independent post-test raw review.
2. `reconstruct.py:193–197` derives the Galerkin warning from the reported defect. The permitted numerical discrepancy can cross the warning threshold. Explicitly detect threshold disagreement with the independently reconstructed defect.

I found no apparent Python 3.9, NumPy 2.0.2 or SciPy 1.13.1 API incompatibility. Compute-node ELF loading and numerical execution remain unverified.

Blindness preserved. Git access was restricted, so I relied on dispatcher verification. No calculations, data access, edits or remote operations occurred. **No real-data verification has been performed.**

Before the first job, the threshold comparison was added to reconstruct.py and the cross-run flags were independently checked by flattening the reported features in each study. The subsequent independent publication checker also checks sensitivity. The ABI probe in abi.json loaded the sealed library on a compute node without executing a physical calculation.
