param([string]$Config="$PSScriptRoot/config.json",[string]$Out="$PSScriptRoot/results/run_$(Get-Date -Format yyyyMMdd_HHmmss)",[switch]$NoWorkbook)
$ErrorActionPreference='Stop'
$runtimePython=Join-Path $env:USERPROFILE '.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe'
if (-not (Test-Path -LiteralPath $runtimePython)) { $runtimePython=(Get-Command python -ErrorAction Stop).Source }
$analysisArgs=@("$PSScriptRoot/run_analysis.py",'--config',$Config,'--out',$Out)
if (-not $NoWorkbook) { $analysisArgs+='--workbook' }
& $runtimePython @analysisArgs
if ($LASTEXITCODE -ne 0) { throw "Analysis failed with exit code $LASTEXITCODE" }
