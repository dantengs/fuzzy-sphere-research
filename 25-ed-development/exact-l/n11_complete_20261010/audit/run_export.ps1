param([string]$OutputPath = (Join-Path $PSScriptRoot 'job3043_export.json'))
$ErrorActionPreference = 'Stop'
$auditOutput = [IO.Path]::GetFullPath($OutputPath)
if (Test-Path -LiteralPath $auditOutput) { throw "Refusing existing export: $auditOutput" }
$auditPartial = $auditOutput + '.' + [Guid]::NewGuid().ToString('N') + '.partial'
$auditSource = Join-Path $PSScriptRoot 'export_v1.jl'
$auditDigest = (Get-FileHash -LiteralPath $auditSource -Algorithm SHA256).Hash.ToLower()
$remoteCommand = "AUDIT_EXPORTER_SHA=$auditDigest OPENBLAS_NUM_THREADS=1 /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --threads=1 - 11 /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40 /nfs/work/researcher/ZhouN11KKFollowup_20260927/scalar_l0 /nfs/work/researcher/ZhouN11KKFollowup_20260927/spin1_l1 /nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924 /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl"
Get-Content -Raw -LiteralPath $auditSource | & 'C:/Windows/System32/OpenSSH/ssh.exe' -o BatchMode=yes cluster-example $remoteCommand | Set-Content -LiteralPath $auditPartial -Encoding utf8
if ($LASTEXITCODE -ne 0) { throw "Remote export failed; partial output preserved: $auditPartial" }
$auditParsed = Get-Content -Raw -LiteralPath $auditPartial | ConvertFrom-Json
if ($auditParsed.schema -ne 'historical-kk-v1-export-v1' -or $auditParsed.exporter_sha256 -ne $auditDigest) { throw "Wrong export schema/source; partial output preserved" }
Move-Item -LiteralPath $auditPartial -Destination $auditOutput
Write-Output $auditOutput
