# Release Notes: v0.5.0 - Geometry-Strict Streaming Nullspace Projection

## 1. Executive Summary
Release **v0.5.0** marks the definitive transition of the Fuzzy Sphere physics engine to **Geometry-Strict Streaming Nullspace Projection**.
This version completely eliminates artificial spectral penalty parameters (mu) and solves the 306.5 GiB companion-sector memory wall that previously caused OOM crashes on N=11 stress tensor sectors.

## 2. Core Architectural Breakthroughs

### 2.1 Complete Abolition of Penalty Methods
- The legacy solver solve_penalized_sector and all references to penalty parameter mu have been removed from the production execution path.
- The eigensolver no longer relies on shifting non-singlet states via artificial penalties H + mu C2 or H_sub + mu (Delta C2)^2.
- Physical eigenvalues are obtained strictly from the exact algebraic nullspace of the Casimir operator.

### 2.2 Streaming Channel Projection (Ephemeral Sector Lifecycle)
- Instead of allocating and holding all 13 companion charge-transition sectors simultaneously (which previously required 306.5 GiB RAM), project_so5_casimir_subspace streams channels sequentially.
- Each companion sector is constructed dynamically, applied to the m-dimensional Krylov basis V, folded into the m x m Gram matrix M_C2, and immediately deallocated via explicit garbage collection and memory purging (sync_purge_memory!).
- **Memory Reduction**: Peak companion sector memory is reduced from 306.5 GiB to <= 20 GiB (an 80%+ reduction), allowing N=11 stress tensor (2L=4, 83.67M dimension) to run smoothly on standard compute nodes without OOM risk.

### 2.3 Subspace Algebraic Nullspace SVD Projection
- In the m-dimensional Krylov subspace (m ~ 72), the projected Casimir operator M_C2 undergoes exact spectral decomposition: M_C2 = Q * Lambda * Q^dagger.
- The target irrep subspace Q_null is extracted where |lambda - c0| < tol_null (c0 = 0.0 for singlet).
- The Hamiltonian is projected directly into this exact irrep subspace: H_null = Q_null^dagger * H_sub * Q_null.
- Guarantees exact Casimir purity (<C2> = c0 +- 1e-12) with zero symmetry leakage into vector or higher multiplet states.

## 3. Retained and Verified Foundational Physics Optimizations
1. **RealNeutral**: 100% Float64 real-arithmetic representation for neutral sectors (q1=q2=0), cutting memory bandwidth and storage by 50%.
2. **StressAnchor**: Tensor-block decomposition via BlockAction and OwnerTile, eliminating massive CSR matrix index storage (80%+ memory savings).
3. **MemoryGovernance**: 5-stage explicit memory synchronization barriers (sync_purge_memory! and malloc_trim(0)) preventing heap fragmentation and virtual memory inflation.
4. **Resilience and Quality Gates**: Atomic raw eigenvalue checkpointing with automatic post-completion cleanup, coupled with strict algebraic convergence (<= 1e-4) and Casimir purity (<= 1e-3) quality gates.

## 4. Verification and Cluster Deployment
- Validated with zero-tolerance static and dynamic audit scripts (	ools/verify_nullspace_architecture.py).
- Pre-compiled and verified on Slurm cluster with Julia 1.11.7.
