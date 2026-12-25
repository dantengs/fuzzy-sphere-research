# Independent native six-flavour reference

`native_fock_baseline.jl` extracts the unchanged `matrix_unit` and `model_terms`
definitions from `models/O5Vector/src/O5Vector.jl`, evaluates them against the
isolated FuzzifiED 2.0.1 runtime, and builds a plain orbital-major Fock basis.
It does not import the candidate three-segment decomposition or its low-r
pseudopotential formula. The model source hash is recorded in every receipt.

All runs use Ne=N, M=0, q1=q2=0, even vector-fermion parity, and benchmark
couplings U1=0.197, h1=-0.0985. No criticality claim is made.

- N=3 and N=4: exact L=0 projection via the full small-parent L2 eigensystem,
  followed by every eigenvalue in that L=0 space.
- N=6: native sparse original-H eigenpairs in the 8772-dimensional parent
  space. No L2 penalty, large dense parent matrix, or claim of complete L=0
  spectral coverage. The optional second argument is the requested count.
- Degenerate energy clusters are first orthonormalized by a thin SVD with a
  rank-loss guard, then resolved with L2 and C2. Native ARPACK's raw vectors
  may be nonorthogonal inside a degenerate eigenspace even when each H residual
  is small; both raw and corrected diagnostics are recorded. Direct residuals
  reveal incomplete symmetry subspaces, and `resolved_L0_indices` includes
  only returned vectors with both L2 expectation and residual below 1e-7.
- Timing includes first-use compilation within each measured phase. Allocated
  bytes and process peak RSS are separate quantities, not a steady-state
  speed comparison to the candidate.

Example:

```powershell
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/oracle/native_fock_baseline.jl 6 32
```

TOML receipts are written here with N and returned-state count in the name.
