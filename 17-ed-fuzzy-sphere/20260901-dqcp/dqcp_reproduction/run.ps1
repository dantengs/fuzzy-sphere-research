param(
    [string]$Julia = "julia",
    [string]$Python = "python",
    [int]$Nm = 7,
    [int]$States = 10,
    [string]$V0 = "",
    [ValidateSet("current", "stress")]
    [string]$Calibrate = "current",
    [int]$Threads = 4
)

$ErrorActionPreference = "Stop"
$projectDir = $PSScriptRoot
$csvPath = Join-Path $projectDir "results\so5_nm${Nm}_spectrum.csv"
$svgPath = Join-Path $projectDir "results\so5_nm${Nm}_spectrum.svg"
$comparisonPath = Join-Path $projectDir "results\table2_comparison.csv"
$comparisonPlot = Join-Path $projectDir "results\table2_comparison.png"

$paperTunedV0 = @{
    6 = "-0.8617"
    7 = "-0.8717"
    8 = "-0.8904"
    9 = "-0.9150"
    10 = "-0.9437"
}
if ([string]::IsNullOrWhiteSpace($V0)) {
    if (-not $paperTunedV0.ContainsKey($Nm)) {
        throw "No paper-tuned V0 is built in for Nm=$Nm. Pass -V0 explicitly."
    }
    $V0 = $paperTunedV0[$Nm]
}

& $Julia --project=$projectDir -e 'using Pkg; Pkg.instantiate()'
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

& $Julia "--threads=$Threads" --project=$projectDir (Join-Path $projectDir "src\so5_dqcp_spectrum.jl") `
    "--nm=$Nm" "--states=$States" "--v0=$V0" "--calibrate=$Calibrate" "--out=$csvPath"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

& $Python (Join-Path $projectDir "scripts\plot_spectrum.py") $csvPath $svgPath
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

if ($Nm -eq 7 -and $V0 -eq "-0.8717" -and $Calibrate -eq "current") {
    & $Python (Join-Path $projectDir "scripts\extract_table2.py") $csvPath `
        $comparisonPath "--plot=$comparisonPlot"
    exit $LASTEXITCODE
}

Write-Host "Skipped the N_orb=7 Table-II comparison for Nm=$Nm, V0=$V0, calibration=$Calibrate."
