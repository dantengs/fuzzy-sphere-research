$ErrorActionPreference = 'Stop'
$kernelPath = 'D:\Program Files\Wolfram Research\Wolfram\14.3\wolfram.exe'
$runs = @(
    @{ Script = 'verify_sneg.wls'; Log = 'sneg.log'; Result = 'sneg_results.json' },
    @{ Script = 'verify_h_factorization.wls'; Log = 'h_factorization.log'; Result = 'h_factorization_results.json' },
    @{ Script = 'verify_reduced.wls'; Log = 'reduced.log'; Result = 'reduced_results.json' }
)
foreach ($run in $runs) {
    $began = [DateTime]::UtcNow
    & $kernelPath -noprompt -script (Join-Path $PSScriptRoot $run.Script) *> (Join-Path $PSScriptRoot $run.Log)
    if ($LASTEXITCODE -ne 0) { throw "Mathematica failed: $($run.Script); inspect $($run.Log)" }
    $resultFile = Get-Item -LiteralPath (Join-Path $PSScriptRoot $run.Result)
    if ($resultFile.LastWriteTimeUtc -lt $began) { throw "No fresh result for $($run.Script)" }
    $result = Get-Content -LiteralPath $resultFile.FullName -Raw | ConvertFrom-Json
    foreach ($check in $result.checks.PSObject.Properties) {
        if ($check.Value -ne $true) { throw "Failed physical check: $($check.Name)" }
    }
    Write-Output "$($run.Script): fresh evidence verified"
}
