# Local N<=8 execution envelope

## Status on 2026-09-01

The locked local environment is now available inside the workspace:

- Julia: `.runtime/julia-1.10.12/bin/julia.exe`
- depot: `.julia-depot`
- project: `dqcp_reproduction/Project.toml`

The Julia archive SHA-256 was checked against the official Julia 1.10.12 value
before extraction. `Pkg.resolve()`, `Pkg.instantiate()`, and precompilation have
completed. A local Ising N=4 smoke calculation agrees exactly with the earlier
N=4 CSV, and an independently stress-tuned SO(5) N=5 OPE point has completed.

The project lockfile is the reproducibility authority:

| component | exact locked version |
| --- | --- |
| Julia | 1.10.12 |
| FuzzifiED | 1.3.0 (`1098d72c41271978ecb1053b137cf374f8b21824`) |
| FuzzifiED_jll | 1.2.4+0 (`ca34b4516676853c8bd82e91f23b04819561701c`) |
| Arpack_jll | 3.5.2+0 |
| LLVMOpenMP_jll | 22.1.7+0 |
| OpenBLAS_jll | 0.3.23+5 |
| Manifest project hash | `caf797f9c65f7b935ca7d309e8e47f6f1df9342e` |

`Project.toml` permits Julia 1.10--1.12, but a locked replay requires Julia
1.10.12. The harness rejects all other versions and never calls
`Pkg.instantiate()`.

## Resource evidence and safe-run matrix

Existing one-process, one-Julia-thread blocked-OPE records are the resource
evidence used here. Each blocked result matched its monolithic counterpart in
13/13 numerical checks.

| N | blocked cumulative wall | blocked peak RSS | monolithic peak RSS | blocked basis peak |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 71.394 s | 443.5 MiB | 404 MiB | 31 |
| 6 | 67.149 s | 451.6 MiB | 402.7 MiB | 2,275 |
| 8 | 180.798 s | 1,020 MiB | 6.659 GiB | 261,498 |

The existing notes give N=7 a weight-zero block of 8,245, a `(1,1)` block of
185,713 with 11,837,481 Hamiltonian nonzeros, and an approximately 40-second
selected-state OPE calculation. There is no local peak-RSS record for N=5/N=7
or for the spectrum runner, so the following are admission caps, not runtime
predictions.

| N | free-RAM gate | per-process cap | timeout | safe disposition |
| ---: | ---: | ---: | ---: | --- |
| 4 | 4 GiB | 2 GiB | 10 min | deterministic smoke only |
| 5 | 8 GiB | 4 GiB | 20 min | spectrum or blocked OPE at reconstructed V/U=0.86429 |
| 6 | 8 GiB | 4 GiB | 30 min | spectrum or blocked OPE |
| 7 | 12 GiB | 8 GiB | 45 min | spectrum or blocked OPE |
| 8 | 16 GiB | 12 GiB | 90 min | one isolated spectrum or blocked-OPE run |

Runs are sequential. Julia and OpenBLAS are forced to one thread; FuzzifiED and
OpenMP receive at most 16 worker threads. On the declared 64 GiB host with
about 37 GiB initially free, N=8 passes the admission gate once a locked runtime
and depot are available. N=9 and N=10 are rejected before any executable is
queried.

## Reproducible harness

[run_local_paper_reproduction.ps1](../../../../17-ed-fuzzy-sphere/20260901-dqcp/dqcp_reproduction/dqcp_analysis/run_local_paper_reproduction.ps1)
checks the N limit, free RAM, Julia version, lockfile SHA-256, wall time, and
process working set. It writes `run_metadata.json`, a JSON record, stdout, and
stderr for each Julia process beside the output artifacts. It neither installs
nor instantiates dependencies. By default it discovers the workspace-local
Julia executable and depot; `-Julia` and `-JuliaDepot` remain explicit overrides.

```powershell
cd 'C:/Users/researcher\Documents\ChatGPT\fuzzy sphere技术学习\dqcp_reproduction\dqcp_analysis'
.\run_local_paper_reproduction.ps1 -Mode smoke -Nm 4
```

This is the deterministic N=4, eight-state DQCP OPE smoke test. Default output is
`dqcp_analysis\local_runs\<timestamp>_n4_smoke\`.

After it agrees with the existing N=4 CSV, run an isolated N=8 blocked OPE:

```powershell
.\run_local_paper_reproduction.ps1 -Mode ope-block -Nm 8 -States 8 -Threads 16 `
  -Julia 'C:\path\to\julia-1.10.12\bin\julia.exe'
```

For a paper-tuned spectrum, use `-Mode spectrum` for N=5, N=6, N=7, or N=8.
The coupling is stress-tuned, while the reported dimensions use the conserved
current to set the energy scale, matching Table II. N=8 spectrum has no direct peak-RSS benchmark, so inspect the
recorded peak before another run. If Windows telemetry is unavailable, pass an
independently measured value such as `-AvailableMemoryGiB 37`; it is recorded
but does not bypass the N, time, or process-cap guards. `-DryRun` creates
nothing and executes no Julia.

## Validation completed in this audit

Python 3.14.6 is available. The deterministic benchmark/parser test succeeded:

```text
python -B -m unittest .\test_benchmark_block_ope.py
Ran 5 tests in 0.068s
OK
```

It used temporary CSVs and cleaned them up. This validates the comparison tool
that produced the existing N=4/6/8 13/13 checks.

The physics smoke run also completed:

- Ising N=4: `Delta_sigma=0.530144`, `Delta_epsilon=1.382099`,
  `f_sigma_sigma_epsilon=0.961441`; every shared CSV field agrees exactly with
  the earlier result and the maximum Hamiltonian residual is `2.443e-14`.
- SO(5) N=5 at reconstructed `V/U=0.86429`: `Delta_stress=2.999999806`,
  `f_phi_phi_S=0.144804`, `f_phi_phi_J=0.741859`, `f_phi_phi_T=1.132325`, and
  `f_phi_phi_stress=0.080367`; conjugacy error is `2.22e-16` and maximum
  Hamiltonian residual is `1.57e-8`.

## Next safe action

1. Use the completed N=5 point together with N=6..9 only for the paper's stated
   OPE fit window; mark N=5's coupling as locally reconstructed rather than
   paper-tabulated.
2. The Ising Table-I extraction now evaluates all 13 paper estimators at
   N=4/6/8, including local `O_epsilon(l=2)`, signed matrix elements, and
   scalar/spin-2 adjoint checks. Treat them as raw low-N diagnostics only.
3. Run N=8 only after the same implementation passes the low-N operator and
   normalization checks, and run it as one isolated process.
4. Do not run or schedule N=9/N=10 locally.
