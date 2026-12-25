$ErrorActionPreference = 'Stop'
$env:JULIA_DEPOT_PATH = 'X:/research/fuzzy sphere计算优化/review/zhou_public_smalltest_20261001/depot;X:/research/fuzzy sphere计算优化/.julia-depot'
$juliaRepair = 'X:/research/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe'
$repairEnv = Join-Path $PSScriptRoot 'env'
foreach ($testRepair in @('test_repair.jl','test_invariants.jl','test_precision.jl','test_ising.jl','test_limits.jl')) {
    & $juliaRepair --compiled-modules=no --check-bounds=yes --project=$repairEnv (Join-Path $PSScriptRoot $testRepair)
    if ($LASTEXITCODE -ne 0) { throw "Repair test failed: $testRepair" }
}
