param([Parameter(Mandatory=$true)][string]$Config,
 [string]$Julia='julia.exe')
$ErrorActionPreference='Stop'
$projectDir=Split-Path $PSScriptRoot -Parent
$env:JULIA_DEPOT_PATH="$(Split-Path $projectDir -Parent)\depot;C:\Users\example\AppData\Local\Temp\codex-o5-dmrg-depot-20260829;C:\projects\fuzzy sphere计算优化\.julia-depot"
$env:JULIA_NUM_PRECOMPILE_TASKS='2'
& $Julia --startup-file=no --threads=4 "--project=$projectDir" "$PSScriptRoot\run.jl" $Config
exit $LASTEXITCODE
