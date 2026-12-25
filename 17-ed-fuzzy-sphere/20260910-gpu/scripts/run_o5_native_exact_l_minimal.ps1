[CmdletBinding()]
param(
    [string]$N = '6,7,8',
    [ValidateSet('00p','00m','10p','10m','20p','20m','11m')][string]$Sector = '00p',
    [ValidateRange(0,64)][int]$Ell = 0,
    [string]$Output = ''
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$paper = 'E:\CodeXFiles\fuzzy sphere技术学习\outputs\arxiv_2609_11675_impact_study\source\FuzzySphereLDiag-src\FuzzySphereLDiag.jl-main'
$julia = 'E:\CodeXFiles\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
$env:JULIA_DEPOT_PATH = "$root\.julia-depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
$env:JULIA_LOAD_PATH = "$root;$paper;@stdlib"
$env:JULIA_NUM_THREADS = '1'
$destination = if ([string]::IsNullOrWhiteSpace($Output)) {
    Join-Path $root 'results\paper-native-exact-l'
} elseif ([System.IO.Path]::IsPathRooted($Output)) {
    [System.IO.Path]::GetFullPath($Output)
} else {
    [System.IO.Path]::GetFullPath((Join-Path $root $Output))
}

& $julia --startup-file=no --project=$root `
    (Join-Path $root 'scripts\run_o5_native_exact_l_minimal.jl') `
    "--N=$N" "--sector=$Sector" "--ell=$Ell" "--output=$destination"
if ($LASTEXITCODE -ne 0) { throw "Native exact-L run failed with exit code $LASTEXITCODE" }
