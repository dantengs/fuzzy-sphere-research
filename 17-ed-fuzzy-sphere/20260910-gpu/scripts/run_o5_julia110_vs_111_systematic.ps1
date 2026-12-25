[CmdletBinding()]
param(
    [ValidateRange(2,10)][int]$Repeats = 2,
    [string]$RunId = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$runRoot = Join-Path $root "results\julia-runtime-comparison\systematic-$RunId"
if (Test-Path -LiteralPath $runRoot) {
    throw "Refusing to overwrite systematic run root: $runRoot"
}
New-Item -ItemType Directory -Path $runRoot | Out-Null

$launcher = Join-Path $PSScriptRoot 'run_o5_native_exact_l_runtime_compare.ps1'
foreach ($repeat in 1..$Repeats) {
    $versions = if (($repeat % 2) -eq 1) {
        @('1.10.12','1.11.7')
    } else {
        @('1.11.7','1.10.12')
    }
    foreach ($n in 6,7,8) {
        foreach ($version in $versions) {
            $tag = $version.Replace('.','')
            $output = Join-Path $runRoot "N$n-julia$tag-r$repeat"
            Write-Host "BENCHMARK_START N=$n Julia=$version repeat=$repeat output=$output"
            & $launcher -N $n -JuliaVersion $version -CompiledModules yes -OutputDirectory $output
            Write-Host "BENCHMARK_DONE N=$n Julia=$version repeat=$repeat"
        }
    }
}

& (Join-Path $PSScriptRoot 'summarize_o5_julia_runtime_comparison.ps1') -RunRoot $runRoot
Write-Host "SYSTEMATIC_RUN_ROOT=$runRoot"

