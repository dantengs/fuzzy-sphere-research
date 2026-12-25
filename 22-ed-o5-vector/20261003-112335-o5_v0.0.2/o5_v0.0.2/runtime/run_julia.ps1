param([Parameter(Mandatory=$true,Position=0)][string]$ScriptPath,
      [Parameter(ValueFromRemainingArguments=$true)][string[]]$ScriptArgs)
$ErrorActionPreference='Stop'
$RuntimeRoot=$PSScriptRoot
$WorkspaceRoot=Split-Path (Split-Path $RuntimeRoot -Parent) -Parent
$CachedDepot=if ($env:O5_JULIA_DEPOT_CACHE) {$env:O5_JULIA_DEPOT_CACHE} else {'E:/CodeXFiles/fuzzy sphere计算优化/.julia-depot'}
$env:JULIA_DEPOT_PATH="$RuntimeRoot/depot;$WorkspaceRoot/.julia-depot;$CachedDepot"
$env:JULIA_PKG_PRECOMPILE_AUTO='0'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='2'
& 'E:/CodeXFiles/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --compiled-modules=no --threads=2 "--project=$RuntimeRoot" $ScriptPath @ScriptArgs
exit $LASTEXITCODE
