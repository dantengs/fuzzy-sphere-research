# Sequential backend matrix on ONE read-only checkpoint. Each case is a fresh Julia process.
# Example (fast, ~10-20 min total):
#   ./scripts/bench_matrix.ps1 -Checkpoint ..\v0.0.1\results\N6_g090\vacuum.mps.jls -N 6 -Chi 384 -OutDir .\bench\N6_chi384
# Real target (slow, one sweep per case ~3-4 min baseline):
#   ./scripts/bench_matrix.ps1 -Checkpoint ..\v0.0.1\results\N8_converge\vacuum.mps.jls -N 8 -Chi 3072 -OutDir .\bench\N8_chi3072 -Sweeps 1 -Warm 0
param([Parameter(Mandatory=$true)][string]$Checkpoint,[Parameter(Mandatory=$true)][int]$N,
 [Parameter(Mandatory=$true)][int]$Chi,[Parameter(Mandatory=$true)][string]$OutDir,
 [int]$Sweeps=2,[int]$Warm=1,[string]$Cases='all',
 [string]$Julia='E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe')
$ErrorActionPreference='Stop'
$projectDir=Split-Path $PSScriptRoot -Parent
$env:JULIA_DEPOT_PATH="$(Split-Path $projectDir -Parent)\depot;C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829;E:\CodeXFiles\fuzzy sphere计算优化\.julia-depot"
$env:JULIA_NUM_PRECOMPILE_TASKS='2'
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
# name, threads, blas, combine, splitblocks, lambdaL, lambdaC
$all=@(
 # NOTE: ITensors 0.9.30 (pinned) has no enable_combine_contract, so no combine cases.
 @('A_baseline_v001',8,1,'false','true',5,5),
 @('C_nosplit',8,1,'false','false',5,5),
 @('E_blas8',1,8,'false','false',5,5),
 @('G_baseline_bareH',8,1,'false','true',0,0))
foreach($c in $all){
 if($Cases -ne 'all' -and -not ($Cases.Split(',') -contains $c[0])){continue}
 $env:DQCP_BLAS="$($c[2])";$env:DQCP_COMBINE=$c[3];$env:DQCP_SPLITBLOCKS=$c[4]
 $env:DQCP_LAMBDA_L="$($c[5])";$env:DQCP_LAMBDA_C="$($c[6])"
 $env:DQCP_SWEEPS="$Sweeps";$env:DQCP_WARM="$Warm"
 $out=Join-Path $OutDir "$($c[0]).toml"; $log=Join-Path $OutDir "$($c[0]).log"
 Write-Host "=== $($c[0]) threads=$($c[1]) blas=$($c[2]) combine=$($c[3]) split=$($c[4]) lambda=$($c[5]),$($c[6])"
 & $Julia --startup-file=no "--threads=$($c[1])" "--project=$projectDir" "$PSScriptRoot\bench_backend.jl" $Checkpoint $N $Chi $out *>&1 | Tee-Object -FilePath $log
 if($LASTEXITCODE -ne 0){Write-Warning "$($c[0]) failed (exit $LASTEXITCODE); see $log"}
}
try { & python "$PSScriptRoot\summarize_bench.py" $OutDir } catch { Write-Warning "summary skipped (needs Python 3.11+): $_" }
