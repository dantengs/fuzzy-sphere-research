# Full-m-scheme exact-L penalty CUDA baseline

Date: 2026-09-13  
Branch: `codex/exact-l-minimal-o5-pilot`

## Accepted result

This checkpoint predates the paper-native six-tower pilot. The accepted fast
path is limited to the lowest eight physical states in the
O(5) `00p`, `L=0` sector. It keeps the full m-scheme sparse representation and
does not claim a native coupled exact-L basis. It is an old-method comparison
baseline, not an implementation of arXiv:2609.11675's J-scheme.

The final N=8 run is
`results/exact-l-penalty/20260913-n8-00p-l0-cuda-physical-fast-final`.
Against the preceding CUDA run
`results/exact-l-penalty/20260913-n8-00p-l0-cuda-r2-final`:

| Metric | Previous | Physical-fast | Ratio/change |
|---|---:|---:|---:|
| CPU operator build | 61.761 s | 45.923 s | 1.35x faster |
| GPU eigensolve | 69.118 s | 48.731 s | 1.42x faster |
| Full externally sampled run | 235.989 s | 111.819 s | 2.11x faster |
| Peak total device use | 9276 MiB | 8944 MiB | 332 MiB lower |
| Maximum energy difference | - | 2.89e-15 | pass |
| Maximum published H residual | 3.97e-13 | 5.04e-13 | pass |
| Maximum published L2 residual | 2.17e-12 | 1.98e-12 | pass |

The new in-function physical calculation took 99.486 s: 45.923 s operator
build, 0.356 s GPU CSC/initial-vector transfer, 48.731 s Arnoldi, 0.162 s
device-to-host transfer, and 3.844 s CPU postprocessing. Exact-L dimension
census is off by default because it is not required for the physical spectrum;
the earlier N=8 census took about 82 s.

## Implemented changes

- Construct only H and L2 for the physical CUDA path; do not construct C2.
- Form `H + mu*L2` by sparse addition instead of a third FuzzifiED OpMat basis
  traversal.
- Transfer the full CSC once and keep it resident for the entire eigensolve.
- Call KrylovKit directly, preserving convergence count, iterations, operation
  count, and residual estimates.
- Reduce the validated N>=7 eight-state request from 32 states / Ncv 96 to
  16 states / Ncv 80.
- Skip the independent dimension census unless explicitly requested.
- Retain full-space H and L2 residual checks for every published state.

## Rejected shortcuts

| N=7 trial | Solve time | Outcome |
|---|---:|---|
| scalar Lanczos, 16 states, Ncv 48 | not promotable | only 6/9 required low-energy states certified |
| Arnoldi, 16 states, Ncv 48 | 19.889 s | only 6/9 states certified |
| Arnoldi, 12 states, Ncv 72 | 19.253 s | small residuals but missed one member of a low-energy triplet |
| Arnoldi, 16 states, Ncv 96 | 28.939 s | passed energies, multiplicities, and residuals |
| Arnoldi, 16 states, Ncv 80 | 24.786 s | passed and selected |
| Arnoldi eager mode, 16 states, Ncv 80 | 26.019 s | passed but slower |

Individual residuals cannot prove that all members of a degenerate eigenspace
were captured. The N>=7 CUDA entry therefore rejects fewer than 16 solve states
or `Ncv < 80` for an eight-state calculation.

## Remaining acceleration opportunities

1. **Prepared persistent session and hot starts.** Operator construction is
   about 46% of the current N=8 physical time. Keep the basis, component
   matrices, device CSC, and previous low-energy subspace alive across coupling
   scans. A repeated solve could avoid almost all build and startup work.
2. **True block SpMM eigensolver.** The current Arnoldi solve is about 49% of
   physical time and required 3084 operator applications. A custom thick-restart
   block Lanczos, LOBPCG, or Chebyshev-filtered subspace iteration should apply
   the CSC to a dense vector block with cuSPARSE SpMM. This is the main route to
   better GPU occupancy while preserving degeneracies. KrylovKit's current
   block representation applies vectors separately, so changing only the
   algorithm name does not obtain this benefit.
3. **GPU postprocessing.** Rayleigh-Ritz actions and H/L2 residual evaluation
   can use resident sparse matrices and dense blocks. The current ceiling is
   only 3.844 s per N=8 run, so this follows the solver work.
4. **Memory-oriented symmetric storage.** A no-atomic or two-pass half-CSC
   kernel can reduce operator storage and make larger N feasible. The existing
   atomic half-CSC proof of concept is correctness evidence, not yet a speedup.
5. **Native exact-L basis.** At N=8 the vector dimension would fall from 411905
   to 10442 (39.45x). This is the highest-leverage large-N change, but is a
   separate basis/operator construction project rather than a CUDA-only swap.

Host/device transfers are below 0.6 s combined and are not a useful immediate
optimization target. During the high-memory portion of the final run, sampled
device-wide utilization averaged roughly 45%; this is a heuristic WDDM metric,
not a kernel occupancy measurement, but it is consistent with headroom for a
batched SpMM solver.
