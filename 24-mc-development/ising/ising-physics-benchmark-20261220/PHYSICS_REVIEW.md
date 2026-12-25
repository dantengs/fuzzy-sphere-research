# N5 physics review

**CLEAN · PHYSICS_READY_FOR_N5** for the stated prototype after recording these inputs. No empirical exposure, model evaluation, reference spectrum or production run. No physical correction required. N10 and N15 remain conditional.

* MC 1e6bd982402fdf9d95c269e3924c095bbb377666 supersedes c9b80d3cf784796db530358701f0e01fae3d1df6. ED ec4f070c0cfadd6fc986064eb0a03fbf35aa8343. Both share BENCHMARK_CONTRACT.md at 4cf505c75a68e8df489eadfcd289346ccb511c14, SHA-256 66c1f6e8a572bca8371772bfa889eefc44b5105347cfd6be6e5770c25a0ccb34.
* ED specifies Julia 1.11.7 and Zhou's FuzzifiED.jl 2.0.1, upstream 877d1403f97a7044645af48df5caa8cd0e211a8a. Record actual runtime versions. MC PCG64 [2026122606,N,point,grid], 64 blocks × 64 independent pairs, N5 batch 16. Both use point 3r+c with h=(2.844,3.160,3.476), V1=(1.8,2,2.2), V0=9.5.

## Physics findings

Lowering the stretched and antisymmetric highest orbital pairs gives the normalized binomial vector and its (i−j) multiple. Package GetIntMatrix uses J=N−l and the incoming 3j ordered i,j. The phases cancel and 2J+1 supplies the CG normalization. ED checks every ordered block. Explicit up/down projectors in GetDenIntTerms count each unlike pair once, without a contraction or offset. Both use −h Pauli X.

MC factors U in Hermitian coordinates, checks reconstruction and samples genuine independent one-body Gaussian exponential products. Only cross-flavor contractions survive at quadratic order, yielding −dt V. Noncommutation permits O(dt²) local and O(dt) accumulated error. The positive scalar coefficient is Tr(U)/N. At Ne=N the imaginary scalar commutes and its variance 1/2 gives exp(−beta lambda0 N/4) across both halves together. The code applies it once to G and K. The phase diagnostic refers to the remaining fields. No deterministic many-body substitution.

SVD rotates occupied columns by U,V and restores det(U)det(V†). Omitting one or two singular values yields the cofactors. The antisymmetric up/down minors over i<j have the correct sign and multiplicity without overlap division. Random nonphysical N5 complex Slaters and arbitrary tensors agreed with independent spectator determinants to 2.13e−14 absolute or better, including rank-deficient overlaps. A separate full-rank overlap with smallest singular value 1e−13 passed at 2e−12 absolute tolerance. Explicit deletion of 64 synthetic blocks reproduced joint energy, signed-gap and phase covariance at 1e−14. These are algebra checks only. Julia execution was not tested.

D has L0+. On single flips L−L+ is the path Laplacian with edge weight (i+1)(N−1−i). Constant, m and traceless quadratic columns have eigenvalues 0,2,6 and X negative. ED uses one-based sites 2i+1+flavor bit, conjugate configuration weights and the same ascending-creator signs. Flavor exchange includes permutation signs. Rotation phases cancel creator reversal on singly occupied configurations and give (−1)^L at M=0. N5 resolves complete L² subspaces within X and rotation blocks before minimizing H. The separate exponential uses the whole block. Cross-block zeros follow from symmetry, with L0−/L2− computed explicitly.

## Comparison and enlargement

The scripts produce separate inputs. The coordinator must join by N, point, beta and label, retaining both dt values and all 144 MC rows even on failure. Show energy and signed difference from L0+ with SE, MC minus matching finite target, MC minus sector minimum, and finite minus minimum for both energies and differences. Include reference residuals, missing reasons, unresolved flags and every G,K entry with SE. A missing L0+ invalidates dependent gaps. Joint delete-block covariance preserves shared-reference correlations. Independent grid changes use quadrature.

PLAN.md matches acceptance before enlargement. Require all nine points and four labels, converged ED, local support, phase, precision, bias and change checks, all matching-time matrix checks and finite energies/gaps within 4 SE + 0.05. Additionally require primary (0.02,0.00125) energies and gaps within 4 SE + 0.10 of sector minima and their differences. Report the whole size before proceeding. Any missing or failed requirement stops enlargement. Apply again at N10 before N15. Sparse larger-size searches have separate completeness limits.

One column per sector gives a finite-time variational quotient, potentially above the true minimum. Gap biases can have either sign. Agreement at short time alone establishes neither accurate low levels nor CFT dimensions. L0+ is the chosen reference without a global ground-state assumption.
