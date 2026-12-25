param([string]$Config="$PSScriptRoot/config.json",[string]$Out="$PSScriptRoot/results/run_$(Get-Date -Format yyyyMMdd_HHmmss)",[switch]$NoWorkbook,[string]$Archive='',[string]$Python='')
$ErrorActionPreference='Stop'
$env:PYTHONIOENCODING='utf-8'
$runtimePython=$Python
if (-not $runtimePython) { $runtimePython=Join-Path $env:USERPROFILE '.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe' }
if (-not (Test-Path -LiteralPath $runtimePython)) { $runtimePython=(Get-Command python -ErrorAction Stop).Source }
$analysisArgs=@("$PSScriptRoot/run_analysis.py",'--config',$Config,'--out',$Out)
if (-not $NoWorkbook) { $analysisArgs+='--workbook' }
if ($Archive) { $analysisArgs+=@('--archive',$Archive) }
& $runtimePython @analysisArgs
if ($LASTEXITCODE -ne 0) { throw "Analysis failed with exit code $LASTEXITCODE" }
