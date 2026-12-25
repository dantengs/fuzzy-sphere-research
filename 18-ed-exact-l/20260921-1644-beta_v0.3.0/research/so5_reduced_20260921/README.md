# Two independent SO(5) feasibility jobs

Authorized 2026-09-21: submit dimension counting and N6 stress-singlet prototype concurrently. Existing production jobs and files remain untouched.

## 1. Exact dimensions

`dimensions.jl OUT 8 9 10 11 12` computes the coefficients of the fermionic exterior-power character over orbital 2M and spinor weights (+/-1,0),(0,+/-1), at Ne=2N. Multiplying by the SU(2) and C2 Weyl denominators gives exact irreducible multiplicities. Integer counting uses Int64 (the complete largest Fock dimension C(48,24) fits); final dimension closure uses BigInt.

It checks nonnegative multiplicities, every L slice against weight counts, and the full sum against C(4N,2N). Output includes all nonzero representations and L=0,1,2 targets singlet/vector/adjoint/symmetric-traceless. These counts precede particle-hole and other discrete projections. Vector/block memory columns are storage formulas, not measured solver RSS. No H is constructed.

Local preflight: N4 and N6 full character closure passed, respectively 12870 and 2704156 total states.

## 2. Direct reduced operator prototype

`stress_prototype.jl 6 OUT` selects the production stress L=2, q=(0,0), C=X1=X2=X=+1 sector. It extracts real simple-root matrices from the actual gamma generators, confirms Cartan shifts, and finds the common raising kernel. This small-N dense kernel is deliberately an oracle/prototype, not the scalable CFP basis promised for future large-N work.

The reduced density and pair operators are assembled directly by contracting the existing R13/R24 interaction factors with group-local basis slices. No full H matrix or full H action is used for that assembly. Subsequent diagonalization and matvec benchmarking receive only the reduced matrices. Large-space H, C2, dense root matrices and embeddings are used separately for validation.

Checks: orthogonality; raising annihilation; separate density/pair invariance and root intertwining; agreement with separately applied source H components; all singlet energies against a Casimir-selected reference; full-space H and C2 residuals; rank-2 density insertion under independent bases; total singlet dimension against character counting. Numerical gate is 2e-8 absolute for the recorded small-N checks. This is not a full KK/OPE end-to-end acceptance.

Local preflight: N4 passed with raw/compact/selected dimensions 68/9/4; all 15 checks below 5.7e-13. During development a Julia timing syntax error and unsupported OrbitIsometry matrix multiplication were corrected before passing preflight. No cluster failures are concealed by this record.

Performance: phase times include JIT on first use. Microbenchmarks compare existing matrix-free compact action against a preassembled small dense block, so their ratio is not an algorithmic large-N speedup. Resource wrapper records actual wall/CPU/peak RSS including compilation and validation. Dense full-space validation intentionally increases prototype RSS. Only matrices and checks establish small-N feasibility; recursive basis/CFP cost remains unmeasured.

## Resources and reproducibility

Each job: one exclusive EPYC7J13 node, 16 physical cores, 64 GiB requested RAM, 2h limit. Slurm nomultithread plus measure.py physical affinity binding; no production dependencies. The N6 prototype uses up to four BLAS threads for its small dense algebra. Source snapshot is incrementally uploaded to a new directory under the authorized alpha_0.1.0_memory root. No source/results deletion.

Artifacts: TOML counts/prototype, reduced JLS matrices, resources.json, telemetry.csv, scheduler logs, separate completion markers. A marker denotes only its specified research checks.
