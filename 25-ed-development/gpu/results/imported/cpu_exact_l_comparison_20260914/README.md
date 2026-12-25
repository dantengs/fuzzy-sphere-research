# Local CPU old-M versus native exact-L comparison

This isolated harness runs the real ordinary six-flavour O(5) Hamiltonian

`H = density - 0.197 * gradient - 0.0985 * field`

in sector `00p`, target `L=0`, for `N=6,7,8`. It does not modify the external
prototype or either production project.

## Frozen numerical contract

- Methods: old full M-scheme `H + L²` positive-penalty oracle, and new
  six-tower native exact-L recursive-9j Hamiltonian.
- Julia 1.11.7, FuzzifiED 1.3.0, KrylovKit 0.10.4, FP64, one
  Julia/BLAS/FuzzifiED thread.
- Compiled modules are disabled in every child. This prevents writes to the
  read-only authoritative depot and applies the same source-loading policy to
  every fresh process.
- The same CPU `KrylovKit.Arnoldi` implementation is called for both sparse
  matrices, with `ModifiedGramSchmidt2`, `eager=false`, and `maxiter=1000`.
- `solve_states=16`, `ncv=80`, `tol=1e-8`, two independent cold processes per
  method and N (12 processes total).
- Both methods receive the audited exact-L GPU deterministic coordinate-space
  rule, `v=range(1.0,2.0;length=dimension)`, followed by normalization. The
  dimensions differ, so their byte hashes necessarily differ; the
  initialization semantics are identical.
- The first eight certified `L=0` energies are compared. Sixteen solver states
  retain the validated tail used to avoid an unguarded eight-state cutoff.

`OldMSchemeExactLOracle.jl` is the independent dense N=4 oracle only; it is
hashed for provenance but cannot be used for N=6-8. The runnable old path is
the documented production M-scheme construction in `O5Phase1Common.jl` with
the positive `L²` penalty used by the authoritative benchmark.

The new `O5NativeExactLRecoupled.jl` source is an assembly API, not a CPU solve
API. The harness performs the smallest non-production adapter: both old and
new operators are converted to FP64 sparse CSC matrices and passed to the
same CPU Arnoldi implementation. No solver source is changed, `ncv=80` is
passed explicitly, and the native dimensions (284, 1456, 10442) all exceed 80.

## Commands

From PowerShell:

```powershell
Set-Location 'X:\research\O5 vector model fuzzy sphere\dqcp_reproduction\o5_run\cpu_exact_l_comparison_20260914'

# Checkpoint run only: two fresh processes, old/new at N=6, repeat 1.
.\run_all.ps1 -Mode Smoke

# After reviewing the smoke evidence: all 12 fresh processes.
.\run_all.ps1 -Mode Full
```

Each case writes `worker.json`, `process.json`, `result.json`, `spectrum.csv`,
and raw stdout/stderr under a unique timestamped result directory. The run
root contains `summary.json` and `summary.csv`. `process.json` records cold
wall time, PID, exit code, sampled baseline RSS, absolute process peak RSS,
and the corresponding incremental peak. `worker.json` records build, solve,
post, and compute-total times; residuals; runtime/thread settings; exact
commands; and SHA-256 hashes for every authoritative source and harness file.

Successful cases define incremental peak RSS relative to `Sys.maxrss()` after
package/source loading and a full GC, immediately before matrix construction;
absolute peak RSS is the larger of 50 ms Windows working-set samples and the
native process high-water mark.

The launcher is local CPU-only: it imports neither the CUDA benchmark wrapper
nor a GPU solver and clears `CUDA_VISIBLE_DEVICES` in every child process.
Traceable case names have the form
`o5_cpu_<oldm|exactl>_n<N>_00p_l0_s16_ncv80_tol1e-8_fp64_r<repeat>`.
