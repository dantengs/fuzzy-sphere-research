# Runs only local audit scripts; never SSHs or modifies frozen inputs.
$ErrorActionPreference = 'Stop'
$auditDir = $PSScriptRoot
python (Join-Path $auditDir 'independent_kk_audit.py') test
if ($LASTEXITCODE -ne 0) { throw 'General tool tests failed' }
python (Join-Path $auditDir 'check_primitives.py') test
if ($LASTEXITCODE -ne 0) { throw 'Primitive decoder tests failed' }
python (Join-Path $auditDir 'summarize_science.py') test
if ($LASTEXITCODE -ne 0) { throw 'Science summary tests failed' }
$exportDir = Join-Path $auditDir 'primitive_export'
if (-not (Test-Path -LiteralPath (Join-Path $exportDir 'N5.toml'))) {
    $extractCode = @'
import sys,tarfile
from pathlib import Path
p=Path(sys.argv[1]); d=p/'primitive_export'; d.mkdir(exist_ok=True)
with tarfile.open(p/'primitive_export.tar.gz') as f:
    ms=[m for m in f.getmembers() if m.isfile()]
    expected={f'N{n}.{ext}' for n in range(5,11) for ext in ('bin','toml')}
    assert len(ms)==12 and {m.name.removeprefix('./') for m in ms}==expected
    for m in ms: f.extract(m,d,filter='data')
'@
    $extractCode | python - $auditDir
    if ($LASTEXITCODE -ne 0) { throw 'Primitive extraction failed' }
}
python (Join-Path $auditDir 'independent_kk_audit.py') audit
if ($LASTEXITCODE -ne 0) { throw 'Exact inventory audit failed' }
python (Join-Path $auditDir 'check_primitives.py') audit --export $exportDir
if ($LASTEXITCODE -ne 0) { throw 'Independent primitive audit failed' }
python (Join-Path $auditDir 'summarize_science.py') build
if ($LASTEXITCODE -ne 0) { throw 'Science summary failed' }
