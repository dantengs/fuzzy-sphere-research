param([Parameter(Mandatory=$true)][string]$Config,
 [string]$Julia='E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe')
$ErrorActionPreference='Stop'
$projectDir=Split-Path $PSScriptRoot -Parent
$env:JULIA_DEPOT_PATH="$(Split-Path $projectDir -Parent)\depot;C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829;E:\CodeXFiles\fuzzy sphere计算优化\.julia-depot"
$env:JULIA_NUM_PRECOMPILE_TASKS='2'
& $Julia --startup-file=no --threads=4 "--project=$projectDir" "$PSScriptRoot\run.jl" $Config
exit $LASTEXITCODE
