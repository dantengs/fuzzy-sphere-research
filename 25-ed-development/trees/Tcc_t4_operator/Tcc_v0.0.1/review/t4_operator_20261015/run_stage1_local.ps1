param(
    [ValidateRange(4,7)][int[]]$N = @(4,5),
    [string]$Julia = 'X:\research\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe',
    [string]$Depot = 'X:\research\fuzzy sphere计算优化\.julia-depot',
    [ValidateRange(1,8)][int]$Threads = 4,
    [string]$OutputRoot = (Join-Path $PSScriptRoot 'local_results')
)
$ErrorActionPreference = 'Stop'
$couplings = @{4=0.887058;5=0.8642902899515241;6=0.8614354464649371;7=0.8715829719358338}
if (!(Test-Path -LiteralPath $Julia -PathType Leaf)) { throw "Julia executable missing: $Julia" }
$stageEnv = Join-Path $PSScriptRoot 'local_env'
if (!(Test-Path -LiteralPath (Join-Path $stageEnv 'Manifest.toml'))) {
    throw 'Instantiate local_env first using setup_local_env.jl; see STAGE1_RESULTS.md.'
}
$previousDepot = $env:JULIA_DEPOT_PATH
try {
    $env:JULIA_DEPOT_PATH = $Depot
    foreach ($size in $N) {
        $gText = $couplings[$size].ToString('R',[System.Globalization.CultureInfo]::InvariantCulture)
        $runDir = Join-Path $OutputRoot "N$size"
        $refDir = Join-Path $OutputRoot "N${size}_reference"
        $timer = [System.Diagnostics.Stopwatch]::StartNew()
        & $Julia --startup-file=no "--threads=$Threads" "--project=$stageEnv" (Join-Path $PSScriptRoot 'stage1_fullbasis.jl') $size $gText $runDir "--threads=$Threads"
        if ($LASTEXITCODE -ne 0) { throw "Full-Fock check failed at N=$size" }
        & $Julia --startup-file=no "--threads=$Threads" "--project=$stageEnv" (Join-Path $PSScriptRoot 'stage1_tcc_reference.jl') $size $gText $refDir
        if ($LASTEXITCODE -ne 0) { throw "Tcc reference failed at N=$size" }
        & $Julia --startup-file=no (Join-Path $PSScriptRoot 'stage1_audit.jl') $runDir $refDir
        if ($LASTEXITCODE -ne 0) { throw "Audit failed at N=$size" }
        $timer.Stop()
        [pscustomobject]@{N=$size;g=$gText;elapsed_seconds=$timer.Elapsed.TotalSeconds;threads=$Threads} |
            ConvertTo-Json | Set-Content -LiteralPath (Join-Path $runDir 'local_run_timing.json') -Encoding utf8
    }
} finally {
    $env:JULIA_DEPOT_PATH = $previousDepot
}
