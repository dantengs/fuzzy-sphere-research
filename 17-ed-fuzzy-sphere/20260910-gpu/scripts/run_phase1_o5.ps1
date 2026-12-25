[CmdletBinding()]
param(
    [ValidateSet('N4','N6','N7','all')][string]$Batch = 'all'
)

# The runner writes raw stdout/stderr, sampled nvidia-smi data, component JSON,
# and an aggregate receipt. It intentionally never marks a computation accepted.
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$julia = 'C:\Users\researcher\Documents\ChatGPT\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
$depot = Join-Path $root '.julia-depot'
if (-not (Test-Path -LiteralPath $julia)) { throw "Confirmed Julia runtime not found: $julia" }
if (-not (Test-Path -LiteralPath (Join-Path $root 'docs\ai\phase1-o5-contract.json'))) { throw 'Frozen Phase 1 contract is missing.' }
if (-not (Get-Command nvidia-smi -ErrorAction SilentlyContinue)) { throw 'nvidia-smi is required for external Phase 1 memory telemetry.' }

$runId = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')
$out = Join-Path $root (Join-Path 'results' (Join-Path 'phase1' $runId))
New-Item -ItemType Directory -Force -Path $out | Out-Null
$env:JULIA_DEPOT_PATH = $depot; $env:JULIA_LOAD_PATH = '@;@stdlib'; $env:JULIA_NUM_THREADS = '1'; $env:CUDA_VISIBLE_DEVICES = '0'
$env:PHASE1_OUTPUT = $out; $env:PHASE1_BATCH = $Batch
$env:PHASE1_CONTRACT_SHA256 = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $root 'docs\ai\phase1-o5-contract.json')).Hash.ToLowerInvariant()
$script = Join-Path $root 'scripts\validate_o5_phase1.jl'
$stdout = Join-Path $out 'phase1.stdout.log'; $stderr = Join-Path $out 'phase1.stderr.log'; $telemetryPath = Join-Path $out 'phase1.nvidia-smi.json'
$raw = @(& nvidia-smi --query-gpu=index,uuid,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)
if ($raw.Count -ne 1) { throw "Phase 1 requires exactly one visible GPU; nvidia-smi returned $($raw.Count)." }
$parts = @($raw[0] -split ',' | ForEach-Object { $_.Trim() })
if ($parts.Count -lt 5) { throw 'Could not parse nvidia-smi baseline.' }
$env:PHASE1_EXTERNAL_USED_BYTES = [string][int64]([double]$parts[3] * 1MB)
$cmd = "& '$julia' -g0 --startup-file=no --history-file=no --project='$root' '$script'"
$env:PHASE1_COMMAND = $cmd
$args = @('-g0','--startup-file=no','--history-file=no',"`"--project=$root`"", "`"$script`"")
$process = Start-Process -FilePath $julia -ArgumentList $args -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
$samples = [System.Collections.Generic.List[object]]::new()
do {
    foreach ($line in @(& nvidia-smi --query-gpu=index,uuid,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)) {
        $sample = @($line -split ',' | ForEach-Object { $_.Trim() })
        if ($sample.Count -ge 5) { $samples.Add([pscustomobject][ordered]@{ timestamp_utc=(Get-Date).ToUniversalTime().ToString('o'); index=[int]$sample[0]; uuid=$sample[1]; total_mib=[double]$sample[2]; used_mib=[double]$sample[3]; utilization_percent=[double]$sample[4] }) }
    }
    $process.Refresh(); if (-not $process.HasExited) { Start-Sleep -Milliseconds 200 }
} while (-not $process.HasExited)
$process.WaitForExit(); $samples | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $telemetryPath -Encoding utf8
$peak = if ($samples.Count) { ($samples | Measure-Object -Property used_mib -Maximum).Maximum } else { $null }
$telemetry = [ordered]@{ path=$telemetryPath; sha256=(Get-FileHash -Algorithm SHA256 -LiteralPath $telemetryPath).Hash.ToLowerInvariant(); samples=$samples.Count; peak_total_used_mib=$peak; limit_mib=7.2*1024; pass=($null -ne $peak -and $peak -le 7.2*1024) }
$components = @{}
foreach ($gate in 'N4','N6','N7') { $path=Join-Path $out "phase1_$gate.json"; if (Test-Path -LiteralPath $path) { $components[$gate] = Get-Content -Raw -LiteralPath $path | ConvertFrom-Json } }
$sourceHashes = @{}
$evidenceSources = @(
    (Get-ChildItem -LiteralPath (Join-Path $root 'scripts') -File | Select-Object -ExpandProperty FullName)
    (Get-ChildItem -LiteralPath (Join-Path $root 'schemas') -Filter 'phase1*.json' -File | Select-Object -ExpandProperty FullName)
    (Join-Path $root 'Project.toml')
    (Join-Path $root 'Manifest.toml')
    (Join-Path $root 'LocalPreferences.toml')
    (Join-Path $root 'test\runtests.jl')
    (Join-Path $root 'docs\ai\phase1-o5-contract.json')
    (Join-Path $root 'docs\ai\phase1-o5-contract.md')
)
foreach ($path in $evidenceSources) { if (Test-Path -LiteralPath $path) { $sourceHashes[$path] = (Get-FileHash -Algorithm SHA256 -LiteralPath $path).Hash.ToLowerInvariant() } }
$branch = (& git -C $root branch --show-current 2>$null); $head=(& git -C $root rev-parse HEAD 2>$null); if ($LASTEXITCODE -ne 0) { $head='unborn' }
$receiptStatus = if ($process.ExitCode -eq 0 -and $telemetry.pass) { 'computed_unvalidated' } else { 'failed' }
$receipt = [ordered]@{ schema_version='phase1-receipt-v1'; status=$receiptStatus; generated_utc=(Get-Date).ToUniversalTime().ToString('o'); batch=$Batch; component_reports=$components; command=$cmd; exit_code=$process.ExitCode; logs=@{ stdout=@{path=$stdout;sha256=(Get-FileHash -Algorithm SHA256 -LiteralPath $stdout).Hash.ToLowerInvariant()}; stderr=@{path=$stderr;sha256=(Get-FileHash -Algorithm SHA256 -LiteralPath $stderr).Hash.ToLowerInvariant()}; nvidia_smi=$telemetry }; provenance=@{ contract_sha256=$env:PHASE1_CONTRACT_SHA256; source_sha256=$sourceHashes; git_branch=$branch; git_head=$head; git_status=@(& git -C $root status --short 2>$null); julia_executable=$julia; julia_depot_path=$depot }; memory_policy=@{ device_memory_limit_gib=7.2; unified_memory_fallback='prohibited'; host_fallback='prohibited'; external_nvidia_smi_required=$true } }
$receiptPath=Join-Path $out 'phase1_receipt.json'; $receipt | ConvertTo-Json -Depth 100 | Set-Content -LiteralPath $receiptPath -Encoding utf8
Set-Content -LiteralPath (Join-Path $out 'phase1_report.md') -Encoding utf8 -Value "# Phase 1 O(5) CUDA evidence: $receiptStatus`n`nRun: ``$runId``. The receipt includes raw-log and telemetry hashes; human review remains required before acceptance."
Write-Host "Phase 1 evidence written to $out ($receiptStatus)."
if ($process.ExitCode -ne 0 -or -not $telemetry.pass) { exit 1 }
