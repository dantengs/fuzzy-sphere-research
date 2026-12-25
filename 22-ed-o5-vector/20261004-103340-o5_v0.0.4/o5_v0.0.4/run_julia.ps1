param([Parameter(Mandatory=$true,Position=0)][string]$ScriptPath,
      [Parameter(ValueFromRemainingArguments=$true)][string[]]$ScriptArgs)
$ErrorActionPreference='Stop'
$RuntimeRoot=Join-Path (Split-Path $PSScriptRoot -Parent) 'o5_v0.0.2/runtime'
$CachedDepot=if($env:O5_JULIA_DEPOT_CACHE){$env:O5_JULIA_DEPOT_CACHE}else{'E:/CodeXFiles/fuzzy sphere计算优化/.julia-depot'}
$env:JULIA_DEPOT_PATH="$RuntimeRoot/depot;$CachedDepot"
$env:JULIA_PKG_PRECOMPILE_AUTO='0'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
& 'E:/CodeXFiles/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --compiled-modules=no --threads=8 "--project=$RuntimeRoot" $ScriptPath @ScriptArgs
exit $LASTEXITCODE
