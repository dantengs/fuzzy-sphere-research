param([string]$PythonPath = '')
$ErrorActionPreference = 'Stop'
if (-not $PythonPath) {
  $bundled = Join-Path $env:USERPROFILE '.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
  $PythonPath = if (Test-Path -LiteralPath $bundled) { $bundled } else { (Get-Command python).Source }
}
function Run-Checked([string[]]$PythonArgs) {
  & $PythonPath @PythonArgs
  if ($LASTEXITCODE -ne 0) { throw "Analysis failed: $($PythonArgs -join ' ')" }
}
# Local analysis only. This script never submits or monitors cluster jobs.
Run-Checked @((Join-Path $PSScriptRoot 'verify_raw.py'))
Run-Checked @((Join-Path $PSScriptRoot 'pipeline\merge_analyze.py'), '--inputs', (Join-Path $PSScriptRoot 'inputs'), '--cg', (Join-Path $PSScriptRoot 'review_norm\cg_factors.json'), '--out', (Join-Path $PSScriptRoot 'tables'))
Run-Checked @((Join-Path $PSScriptRoot 'pipeline\verify_outputs.py'), (Join-Path $PSScriptRoot 'tables'))
Run-Checked @((Join-Path $PSScriptRoot 'check_release.py'))
Run-Checked @((Join-Path $PSScriptRoot 'pipeline\legacy_merge.py'), '--root', $PSScriptRoot, '--old-dir', (Join-Path $PSScriptRoot 'legacy_inputs'))
Run-Checked @((Join-Path $PSScriptRoot 'review_norm\validate_release.py'), (Join-Path $PSScriptRoot 'tables'), '--require-all-sizes')
Run-Checked @((Join-Path $PSScriptRoot 'review_norm\validate_legacy_addon.py'))
Run-Checked @((Join-Path $PSScriptRoot 'build_release.py'))
