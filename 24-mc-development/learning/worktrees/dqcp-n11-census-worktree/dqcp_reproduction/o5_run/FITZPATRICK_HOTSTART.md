# O(5) Fitzpatrick warm-start workflow

The warm start stores one ground-state ARPACK initial vector for each of the
six symmetry sectors used by the generator calculation:

```text
(q1,q2,parity,Ry) = (0,0,0,+/-1), (1,0,1,+/-1), (2,0,0,+/-1).
```

It does **not** restore a completed spectrum or an interrupted Krylov space.
Every run rebuilds the Hamiltonian and recomputes all 48/64 requested states.
The cache only changes the initial vector supplied to ARPACK.

## First (cold) run: create canonical seeds

From the repository root in PowerShell:

```powershell
$env:JULIA_DEPOT_PATH = 'C:/Users/researcher\AppData\Local\Temp\codex-potts-fuzzy-20260829\depot'
$julia = 'C:/Users/researcher\AppData\Local\Temp\codex-potts-fuzzy-20260829\runtime\julia-1.10.12\bin\julia.exe'

& $julia --compiled-modules=no --startup-file=no --threads=1 `
  --project=dqcp_reproduction `
  dqcp_reproduction\o5_run\o5_fitzpatrick_generator.jl 6 `
  --nstates=48 --target-nstates=48 --anchor-nstates=64 `
  --k2-threshold=0.8 --eig-tol=1e-8 --ncv=0 --num-th=16 `
  --checkpoint-dir=dqcp_reproduction\o5_run\results_fitzpatrick_hotstart\checkpoints `
  --resume=false --save-seed=ground --seed-noise=1e-6 `
  --outdir=dqcp_reproduction\o5_run\results_fitzpatrick_hotstart\n6_cold
```

## Second (warm) run: load and refresh the seeds

Use the same numerical parameters and checkpoint directory, but change
`--resume=true` and choose a new output directory:

```powershell
& $julia --compiled-modules=no --startup-file=no --threads=1 `
  --project=dqcp_reproduction `
  dqcp_reproduction\o5_run\o5_fitzpatrick_generator.jl 6 `
  --nstates=48 --target-nstates=48 --anchor-nstates=64 `
  --k2-threshold=0.8 --eig-tol=1e-8 --ncv=0 --num-th=16 `
  --checkpoint-dir=dqcp_reproduction\o5_run\results_fitzpatrick_hotstart\checkpoints `
  --resume=true --save-seed=ground --seed-noise=1e-6 `
  --outdir=dqcp_reproduction\o5_run\results_fitzpatrick_hotstart\n6_warm
```

Replace the positional `6` and the `n6_*` directory names by `7` or `8` for
the other sizes.  Do not run two writers for the same size and checkpoint
directory concurrently.

## Safety and diagnostics

- A seed is stored in canonical physical-configuration coordinates and is
  checked against `N_orb`, all sector labels, the basis dimension, Julia,
  FuzzifiED, the basis source, and the Manifest before use.
- A deterministic relative noise of `1e-6` is added before a multi-state
  solve.  This prevents an exact ground-state vector from trapping Krylov in
  a one-dimensional invariant subspace.
- FuzzifiED 1.3.0's native eigensolver is called with an extra scratch column
  to avoid the wrapper's eigenvector-buffer overrun.
- A seed is overwritten only after all returned states are finite and the
  maximum normalized Hamiltonian residual passes the acceptance limit.
- The output CSV records cache hits, cache I/O, per-sector eigensolver times,
  total diagonalization time, total compute time, and the maximum residual.

## Compare historical, cold, and warm results

The comparison utility is Python-only:

```powershell
python dqcp_reproduction\o5_run\compare_fitzpatrick_hotstart.py `
  --summary-csv dqcp_reproduction\o5_run\results_fitzpatrick_hotstart\comparison_summary.csv
```

For N=6 and N=7 it also checks the historical Fitzpatrick CSVs.  No historical
N=8 Fitzpatrick calculation exists, so the N=8 cold run is the old-mode
baseline for the timing comparison.
