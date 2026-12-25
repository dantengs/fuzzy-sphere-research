[CmdletBinding()]
param(
    [ValidateRange(2, 12)][int]$IsingNm = 12,
    [ValidateRange(2, 12)][int]$CompareNm = 6,
    [ValidateRange(1, 128)][int]$CompareNev = 6,
    [ValidateRange(3, 256)][int]$Ncv = 12,
    [switch]$DiagnosticMemory
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$julia = 'C:\Users\researcher\Documents\ChatGPT\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
$localDepot = Join-Path $root '.julia-depot'
if (-not (Test-Path -LiteralPath $julia)) { throw "Confirmed Julia runtime not found: $julia" }
if (-not (Test-Path -LiteralPath (Join-Path $root 'Project.toml'))) { throw 'Run from the Phase 0 project root.' }
if (-not (Test-Path -LiteralPath (Join-Path $root 'Manifest.toml'))) { throw 'Manifest.toml is missing; run bootstrap_environment.ps1 first.' }
if (-not (Get-Command nvidia-smi -ErrorAction SilentlyContinue)) { throw 'nvidia-smi is required for external peak-memory evidence.' }

$runId = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')
$out = Join-Path $root (Join-Path 'results' $runId)
New-Item -ItemType Directory -Force -Path $out | Out-Null
$env:JULIA_DEPOT_PATH = $localDepot
$env:JULIA_LOAD_PATH = '@;@stdlib'
$env:JULIA_NUM_THREADS = '1'
$env:CUDA_VISIBLE_DEVICES = '0'
$env:PHASE0_OUTPUT = $out
$env:PHASE0_ISING_NM = "$IsingNm"
$env:PHASE0_COMPARE_NM = "$CompareNm"
$env:PHASE0_COMPARE_NEV = "$CompareNev"
$env:PHASE0_NCV = "$Ncv"
$env:PHASE0_DIAGNOSTIC_MEMORY = if ($DiagnosticMemory) { '1' } else { '0' }

$commands = @{}
$exitCodes = @{}
$telemetry = @{}
function Invoke-Gate([string]$Gate, [string]$Script) {
    $stdoutLog = Join-Path $out "gate_$Gate.stdout.log"
    $stderrLog = Join-Path $out "gate_$Gate.stderr.log"
    $telemetryPath = Join-Path $out "gate_$Gate.nvidia-smi.json"
    $preRaw = @(& nvidia-smi --query-gpu=index,uuid,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)
    if ($preRaw.Count -ne 1) { throw "Phase 0 requires exactly one visible GPU; nvidia-smi returned $($preRaw.Count)." }
    $preParts = @($preRaw[0] -split ',' | ForEach-Object { $_.Trim() })
    if ($preParts.Count -lt 5) { throw 'Could not parse the nvidia-smi baseline sample.' }
    $env:PHASE0_EXTERNAL_USED_BYTES = [string][int64]([double]$preParts[3] * 1MB)
    $cmd = "& '$julia' -g0 --startup-file=no --history-file=no --project='$root' '$Script'"
    $commands[$Gate] = $cmd
    $env:PHASE0_COMMAND = $cmd
    $args = @('-g0', '--startup-file=no', '--history-file=no', "`"--project=$root`"", "`"$Script`"")
    $process = Start-Process -FilePath $julia -ArgumentList $args -RedirectStandardOutput $stdoutLog -RedirectStandardError $stderrLog -PassThru -WindowStyle Hidden
    $samples = [System.Collections.Generic.List[object]]::new()
    do {
        $raw = @(& nvidia-smi --query-gpu=index,uuid,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)
        foreach ($line in $raw) {
            $parts = @($line -split ',' | ForEach-Object { $_.Trim() })
            if ($parts.Count -ge 5) {
                $samples.Add([pscustomobject][ordered]@{ timestamp_utc = (Get-Date).ToUniversalTime().ToString('o'); index = [int]$parts[0]; uuid = $parts[1]; total_mib = [double]$parts[2]; used_mib = [double]$parts[3]; utilization_percent = [double]$parts[4] })
            }
        }
        $process.Refresh()
        if (-not $process.HasExited) { Start-Sleep -Milliseconds 200 }
    } while (-not $process.HasExited)
    $process.WaitForExit()
    $exitCodes[$Gate] = $process.ExitCode
    $peak = if ($samples.Count -gt 0) { ($samples | Measure-Object -Property used_mib -Maximum).Maximum } else { $null }
    $limit = if ($DiagnosticMemory) { 8.4 * 1024 } else { 7.2 * 1024 }
    $telemetry[$Gate] = [ordered]@{ samples = $samples.Count; peak_total_used_mib = $peak; selected_limit_mib = $limit; pass = ($null -ne $peak -and $peak -le $limit); path = $telemetryPath }
    $samples | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $telemetryPath -Encoding utf8
}

# Do not stop after a failed gate: the receipt must retain every attempt.
foreach ($entry in @(@('0A', (Join-Path $root 'scripts\verify_cuda_environment.jl')),
                     @('0B', (Join-Path $root 'scripts\verify_upstream_fuzzified_cuda.jl')),
                     @('0C', (Join-Path $root 'scripts\compare_cpu_cuda_smalln.jl')))) {
    try { Invoke-Gate $entry[0] $entry[1] } catch { $exitCodes[$entry[0]] = 255; $_ | Out-File -Append (Join-Path $out "gate_$($entry[0]).stderr.log") }
}

$reports = @{}
foreach ($gate in '0A','0B','0C') {
    $path = Join-Path $out "gate_$gate.json"
    $reports[$gate] = if (Test-Path -LiteralPath $path) { Get-Content -Raw -LiteralPath $path | ConvertFrom-Json } else { @{ status = 'missing'; failures = @('component report was not created') } }
}
$logs = @{}
foreach ($gate in '0A','0B','0C') {
    $stdoutLog = Join-Path $out "gate_$gate.stdout.log"
    $stderrLog = Join-Path $out "gate_$gate.stderr.log"
    $telemetryLog = Join-Path $out "gate_$gate.nvidia-smi.json"
    $logs[$gate] = @{
        stdout = @{ path = $stdoutLog; sha256 = if (Test-Path -LiteralPath $stdoutLog) { (Get-FileHash -Algorithm SHA256 -LiteralPath $stdoutLog).Hash.ToLowerInvariant() } else { $null } }
        stderr = @{ path = $stderrLog; sha256 = if (Test-Path -LiteralPath $stderrLog) { (Get-FileHash -Algorithm SHA256 -LiteralPath $stderrLog).Hash.ToLowerInvariant() } else { $null } }
        telemetry = @{ path = $telemetryLog; sha256 = if (Test-Path -LiteralPath $telemetryLog) { (Get-FileHash -Algorithm SHA256 -LiteralPath $telemetryLog).Hash.ToLowerInvariant() } else { $null } }
    }
}
$gates = @{}
foreach ($gate in '0A','0B','0C') {
    $gates[$gate] = @{ component_status = $reports[$gate].status; exit_code = $exitCodes[$gate]; external_memory_telemetry = $telemetry[$gate]; review_required = $true; accepted = $false }
}
$sourceHashes = @{}
foreach ($path in @((Join-Path $root 'Project.toml'), (Join-Path $root 'Manifest.toml'), (Join-Path $root 'O5_LOCAL_SINGLE_GPU_CUDA_DEVELOPMENT_PLAN_20260907.md')) + @(Get-ChildItem -LiteralPath (Join-Path $root 'scripts') -File | Select-Object -ExpandProperty FullName)) {
    $sourceHashes[$path] = (Get-FileHash -Algorithm SHA256 -LiteralPath $path).Hash.ToLowerInvariant()
}
$gitBranch = (& git -C $root branch --show-current 2>$null)
$gitHead = (& git -C $root rev-parse HEAD 2>$null)
if ($LASTEXITCODE -ne 0) { $gitHead = 'unborn' }
$gitStatus = @(& git -C $root status --short 2>$null)
$receipt = [ordered]@{
    schema_version = 'phase0-receipt-v1'; status = 'computed_unvalidated'; generated_utc = (Get-Date).ToUniversalTime().ToString('o')
    gates = $gates; versions = if ($reports['0A'].environment) { $reports['0A'].environment.versions } else { @{} }
    device = if ($reports['0A'].environment) { $reports['0A'].environment.device } else { $null }
    commands = $commands; logs = $logs; metrics = $reports
    provenance = @{ git_branch = $gitBranch; git_head = $gitHead; git_status = $gitStatus; source_sha256 = $sourceHashes; julia_executable = $julia; julia_depot_path = $localDepot; cuda_visible_devices = '0' }
    memory_policy = @{ default_limit_gib = 7.2; diagnostic_max_gib = 8.4; diagnostic_authorized = [bool]$DiagnosticMemory; unified_memory_fallback = 'prohibited'; host_fallback = 'prohibited' }
}
$receiptPath = Join-Path $out 'phase0_receipt.json'
$receipt | ConvertTo-Json -Depth 100 | Set-Content -LiteralPath $receiptPath -Encoding utf8
$summary = @"
# Phase 0 local CUDA validation: computed, unvalidated

Run: `$runId`

| Gate | Component status | Exit code | Acceptance |
|---|---:|---:|---|
| 0A | $($gates['0A'].component_status) | $($gates['0A'].exit_code) | human review required |
| 0B | $($gates['0B'].component_status) | $($gates['0B'].exit_code) | human review required |
| 0C | $($gates['0C'].component_status) | $($gates['0C'].exit_code) | human review required |

This scaffold never promotes a run to accepted automatically.  See `phase0_receipt.json`,
the three component reports, and SHA-256-addressed stdout/stderr logs.
"@
Set-Content -LiteralPath (Join-Path $out 'phase0_report.md') -Value $summary -Encoding utf8
Write-Host "Phase 0 evidence written to $out (computed_unvalidated)."
$memoryFailureItems = @($telemetry.Values | Where-Object { -not $_.pass })
$exitFailureItems = @($exitCodes.Values | Where-Object { $_ -ne 0 })
if ($exitFailureItems.Count -gt 0 -or $memoryFailureItems.Count -gt 0) { exit 1 }
