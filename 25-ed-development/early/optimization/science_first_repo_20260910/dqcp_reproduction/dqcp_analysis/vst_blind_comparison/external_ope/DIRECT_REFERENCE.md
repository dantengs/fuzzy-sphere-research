# Direct external OPE worker (N=6 cross-check; fail-closed N=7--9 handoff)

This directory is deliberately independent of the generic cache worker and
the N=10 adapter.  It does not read bootstrap artifacts.  It calls the real
`run(opt; return_context=true)` low-N implementation, then recomputes every
needed `K^dagger K` projection with signed complex coefficients.

The locked state order is exact SO(5) Casimir, exact spin, accepted K2
subspace, H diagonalization inside that subspace, then fixed ordinal.  No
external target or nearest-target rule exists in this source.  The stress role
is the lowest-H state after diagonalizing H inside the accepted spin-2 singlet
K2 subspace (fixed H ordinal 1); vacuum/S are scalar singlet H ordinals 1/2.

The source tree is selected by `DQCP_PROJECT_ROOT`; it may point either to the
repository root (containing `dqcp_reproduction`) or directly to the DQCP Julia
project (containing `Project.toml` and `dqcp_k_projection`).  If unset, the
worker uses the repository root three levels above this file.  The resolved
`Project.toml`, `Manifest.toml`, legacy worker, and direct worker are SHA-bound
in `provenance.csv`.  On the remote installation use:

```bash
export DQCP_PROJECT_ROOT=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
julia --project="$DQCP_PROJECT_ROOT" \
  /path/to/direct_external_ope_n6_n9.jl --self-test=true
```

Source-only smoke (no ED or FuzzifiED load):

```powershell
& .\.runtime\julia-1.10.12\bin\julia.exe --startup-file=no `
  .\dqcp_reproduction\dqcp_analysis\external_ope\direct_external_ope_n6_n9.jl `
  --self-test=true
```

Pure unit tests:

```powershell
& .\.runtime\julia-1.10.12\bin\julia.exe --startup-file=no `
  .\dqcp_reproduction\dqcp_analysis\external_ope\test_direct_external_ope_n6_n9.jl
```

N=6 smoke/replay (create-only destination):

```powershell
& .\.runtime\julia-1.10.12\bin\julia.exe --project=. --startup-file=no `
  .\dqcp_reproduction\dqcp_analysis\external_ope\direct_external_ope_n6_n9.jl `
  --nm=6 --states=24 --target-states=36 --nested-target-states=24 `
  --num-th=4 --include-gradient=false `
  --outdir=.\dqcp_reproduction\dqcp_analysis\results\direct_external_ope_n6_replay
```

N=8 handoff smoke (no ED; emits the hashed reuse blocker):

```powershell
& .\.runtime\julia-1.10.12\bin\julia.exe --project=. --startup-file=no `
  .\dqcp_reproduction\dqcp_analysis\external_ope\direct_external_ope_n6_n9.jl `
  --nm=8 --states=24 --target-states=36 --nested-target-states=24 `
  --num-th=4 --include-gradient=false `
  --outdir=.\dqcp_reproduction\dqcp_analysis\results\direct_external_ope_n8_replay
```

N=7--9 are deliberately blocked before ED in this direct worker.  The v7
full-spectrum pair01/07/13 caches already cover their signed, hash-bound
vacuum/S/stress/T_G/phi00 roles; only the missing F/V charged sector pairs
belong in minimal shards.  Invoking this worker with `--nm=7`, `8`, or `9`
produces `N7_N9_REUSE_V7_ZERO_PLUS_MINIMAL_CHARGED_SHARDS`, never redundant ED
or a false `SUCCESS`.

Each published directory is atomically renamed from a same-parent staging
directory and contains `SHA256SUMS` covering both direct and legacy-context
artifacts, provenance and telemetry.  Existing
destinations are never overwritten.  `SUCCESS` means all external-leg,
isolation, component/permutation, adjoint, and five forbidden-channel gates
passed; otherwise the directory contains `BLOCKED` and exact `blockers.csv`.

Four forbidden controls (`VVV`, `VSS`, `VST`, `VTT`) are exact
particle-hole-parity zeros and are recorded with their sector proof.  They are
not evaluated by constructing an incompatible FuzzifiED endpoint (that API
does not validate the caller's off-diagonal parity choice).  `SST`, which is
particle-hole even but SO(5)-forbidden, is checked as the numerical
`<S|Q_G|S>/Z_T` component.

