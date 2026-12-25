# O(5) fuzzy-sphere quick calculation and GPU validation

## Paper-native exact-L status

The paper-native path is now separated strictly from the older full-m-scheme
penalty oracle. `scripts/O5NativeExactLMinimal.jl` recursively couples six
single-flavour highest-weight towers directly to fixed total `L`; its vectors
therefore have the native exact-L dimension. The first implemented ordinary
O(5) operator is the diagonal `n6` field component. Its N=4 spectrum agrees
level by level with an independent dense `L^2` projection to below `1e-12`,
and its N=6,7,8 dimensions agree exactly with the independent identity
`dim(M=L)-dim(M=L+1)`.

```powershell
.\scripts\run_o5_native_exact_l_minimal.ps1 -N '6,7,8' -Sector 00p -Ell 0
```

The density and gradient interactions are not yet implemented in this native
basis. They require six-tower reduced matrix elements and 6j recoupling tasks;
until those are present, no result from this path is described as a full O(5)
Hamiltonian spectrum or full-solver GPU-memory benchmark.

## Full-m-scheme penalty oracle (not the paper-native method)

The isolated projection oracle builds the real N=4 or N=6 O(5) Hamiltonian in the current
FuzzifiED m-scheme sector, diagonalizes `L^2`, projects to one exact total
angular momentum, and solves the projected Hamiltonian:

```powershell
$env:JULIA_DEPOT_PATH=(Resolve-Path '.julia-depot').Path
& '..\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' -g0 --project=. scripts\run_exact_l_o5_pilot.jl --N 4 --sector 00p --ell 0 --nev 8
```

`--mode auto` (the default) applies a 6000-dimensional safety cap. N=6 runs
the full dense projection oracle; N=7 writes an exact fixed-M multiplicity
census and refuses dense projection because one 39751-square FP64 matrix alone
would require about 11.8 GiB. Use `--mode census` to request only this cheap
dimension test at any supported N.

The checked `00p`, L=0 runs give 4450 -> 284 states at N=6 (15.67x),
with a complete physical projected spectrum and residual checks, and
39751 -> 1456 states at N=7 (27.30x) from the exact multiplicity census.
The N=7 number is a target-size result, not evidence that the native coupled
basis or its reduced GPU operator has already been implemented.

For an actual N=7 or N=8 target-L spectrum without dense `L^2`, use the sparse
positive-penalty oracle. The PowerShell entry point samples total device memory
throughout the run and also attempts process-level sampling (which can be
unavailable under Windows/WDDM):

```powershell
.\scripts\run_exact_l_o5_n7.ps1 -Sector 00p -Ell 0 -Nev 8 -Backend cuda
```

The same sparse entry point supports N=8 with `-N 8`; dense projection remains
disabled at that size. CUDA physical runs default to the validated
`SolveStates=16, Ncv=80` fast configuration. The exact-L dimension census is
skipped because it is not needed to obtain or certify the spectrum; add
`-Census` when the dimension report itself is required.

It solves `H + mu*L^2`, applies a returned-subspace Rayleigh--Ritz repair, then
independently checks every published vector against both the original `H` and
`L^2`. On this Windows host it also replaces CUDA.jl's compiler-log pipe with a
temporary-file capture before GPU calls. This produces a physical exact-L
spectrum at N=7 and N=8, but still stores the full m-scheme sparse operator; it is an
oracle for the future native coupled-basis implementation, not that
implementation itself.

If an oversized CUDA solve does not converge its entire requested tail, only a
contiguous low-energy prefix passing the full-space residual gate is retained;
the run still fails unless that prefix contains the requested states plus an
oversolve state for the cutoff-cluster check.

It writes `exact_l_spectrum.csv`, `summary.json`, and, for CUDA runs,
`gpu_telemetry.json` under `results/exact-l-penalty/<UTC-run-id>/`. This is a
physics and dimension oracle:
because it obtains the projector from the already-built m-scheme `L^2`, it does
not yet claim the construction-time or GPU-memory savings of a native coupled
exact-L basis.

The CUDA physical-fast path constructs only `H` and `L^2`, forms
`H + mu*L^2` by sparse addition, transfers that matrix once, and calls
KrylovKit directly so the device CSC remains resident and convergence metadata
is retained. It deliberately keeps Arnoldi: an explicit scalar Lanczos trial
was faster but certified only six of the nine low-energy states needed for the
eight-state result and boundary check. A 12-state Arnoldi trial also missed one
member of a low-energy triplet despite small individual residuals, so N>=7
CUDA runs reject fewer than 16 solve states or `Ncv < 80`.

## Quick start: real N=4 spectrum

Run the real O(5) fuzzy-sphere Hamiltonian for all seven supported sectors and
write the lowest eight energies per sector:

```powershell
.\scripts\run_o5_quick.ps1 -N 4 -Sectors all -Nev 8 -Backend cuda
```

Use one sector with, for example, `-Sectors 11m`, select the exact small-N CPU
reference with `-Backend cpu`, or choose a destination with `-Output <path>`.
The command writes a readable `spectrum.csv`, a compact `summary.json`, and raw
stdout/stderr logs under `results/quick/<UTC-run-id>/`. CUDA is fail-closed: it
never silently substitutes CPU work.

The verified run at `results/quick/20260910T032613918Z` produced 56 rows (seven
sectors times eight states), converged with maximum relative residual
`3.1477430035362073e-9`, and used no fallback. Its CUDA energies agree with
independent dense diagonalization to at worst `1.3e-14`. For `Nev=8`, sectors
`00p`, `00m`, `20m`, and `11m` end inside a degenerate cluster; the terminal,
CSV, and JSON report this explicitly while retaining exactly eight output rows.

The CUDA quick backend is the project-owned FP64 block-8 KrylovKit BlockLanczos
adapter over CUDA/cuSPARSE. The N=4 CPU backend uses full dense symmetric
diagonalization so exact multiplicities are retained.

## Validation project background

This is an isolated, target-local validation project for the upstream FuzzifiED
1.3.0 CUDA extension on one Windows GPU.  It is deliberately **not** an O(5)
production backend and contains no custom CUDA kernel, unified-memory fallback,
host fallback, multi-GPU path, or cache writer.

The only accepted scope is Phase 0A--0C from
`O5_LOCAL_SINGLE_GPU_CUDA_DEVELOPMENT_PLAN_20260907.md`: prove extension
activation, run the unmodified upstream Ising CUDA solve (or its documented
minimal size reduction), and compare the audited safe FuzzifiED/ARPACK CPU
path, upstream GPU CUDA/KrylovKit, and a dense FP64 reference.

## Before running

Do not run `Pkg.add`, `Pkg.update`, or resolve against an arbitrary global
environment. The project pins FuzzifiED 1.3.0, CUDA.jl 5.11.3, KrylovKit
0.10.4, and Julia 1.10.12 exactly. Bootstrap and precompile into the
target-local depot, then retain the generated `Manifest.toml`:

```powershell
.\scripts\bootstrap_environment.ps1
```

The final Gate 0 run uses that local depot alone. The confirmed shared depot is
read-only evidence and is not on the final run's `JULIA_DEPOT_PATH`.
`LocalPreferences.toml` fixes the CUDA artifact runtime to 12.9. Although
CUDA.jl 5.11.3 offers a 13.2-tag artifact, that artifact reports runtime 13.4
under the installed 616.56 driver and triggers CUDA.jl's precompile/runtime
consistency error. The driver is backward-compatible with the pinned 12.9
runtime, which avoids this CUDA 13 minor-version ambiguity.

The launcher uses the confirmed Julia runtime and a depot overlay:

```powershell
Set-Location 'C:\Users\researcher\Documents\ChatGPT\fuzzy sphere × GPU'
.\scripts\run_phase0.ps1
```

For an intentionally reduced official Ising size (only when the default
`nm=12` estimate exceeds the 8.4 GiB diagnostic cap):

```powershell
.\scripts\run_phase0.ps1 -IsingNm 8
```

The launcher refuses a memory estimate above the default 7.2 GiB limit unless
`-DiagnosticMemory` is explicitly supplied; it still refuses anything above
8.4 GiB.  It saves stdout/stderr logs, component JSON, a final receipt, and a
Markdown report under `results/<UTC-run-id>/`.  Generated results are ignored
by git and are never input source code.

The launcher uses Julia `-g0` because CUDA 12.9 `ptxas` rejects non-ASCII file
names embedded in PTX line information and this repository path contains `×`.
Only GPU debug line metadata is disabled; FP64 code generation and numerical
checks are unchanged. External `nvidia-smi` sampling supplies total-device peak
memory evidence in addition to CUDA.jl allocator snapshots.

## Gate semantics

- **0A** requires `CUDA.functional()`, all three extensions, an FP64 CuArray
  operation and synchronization, plus the actual `FuzzifiEDCUDAExt` object.
- **0B** requires finite eigenpairs from the unmodified upstream CUDA API,
  no scalar indexing, and an in-budget preflight estimate.
- **0C** uses an adapted copy of the project's audited FuzzifiED native ARPACK
  wrapper. It allocates `dim × (nst+1)` and preserves every ABI buffer with
  `GC.@preserve`, avoiding the FuzzifiED 1.3.0 wrapper's possible scratch-column
  overrun. GPU calls remain exactly upstream `GetEigensystemCuda`. Independent
  `OpMat` instances are built for CPU, GPU, and dense references because the
  upstream CSC conversion sorts backing arrays in place. Both explicit
  `CuArray` `initvec` and default-initvec paths run three times. The script
  measures residuals, orthogonality, eigenvalue error,
  complete-degeneracy-cluster principal sines, and repetition spread.

`computed_unvalidated` is the only status emitted by this scaffold. A human
reviewer must decide whether the receipts justify marking a gate accepted.

## Structure

- `scripts/verify_cuda_environment.jl` -- Gate 0A
- `scripts/verify_upstream_fuzzified_cuda.jl` -- Gate 0B API oracle
- `scripts/compare_cpu_cuda_smalln.jl` -- Gate 0C numerical comparison
- `scripts/bootstrap_environment.ps1` -- exact local-depot instantiation
- `scripts/run_phase0.ps1` -- Windows logging, isolation, receipt assembly
- `schemas/` -- stable JSON contracts for reports and receipts
- `test/runtests.jl` -- dependency-free numerical-helper checks

The run command, exact package versions, device facts, log hashes, and all
metric values belong in the receipt; a green-looking terminal is not evidence.
