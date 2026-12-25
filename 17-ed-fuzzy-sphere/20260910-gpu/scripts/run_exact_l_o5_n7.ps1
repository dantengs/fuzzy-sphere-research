[CmdletBinding()]
param(
    [ValidateSet(6,7,8)][int]$N = 7,
    [ValidateSet('00p','00m')][string]$Sector = '00p',
    [ValidateSet(0,1)][int]$Ell = 0,
    [ValidateRange(1, 30)][int]$Nev = 8,
    [ValidateSet('cuda','cpu')][string]$Backend = 'cuda',
    [ValidateRange(0.000001, 1000.0)][double]$Penalty = 1.0,
    [ValidateRange(10, 128)][int]$SolveStates = 16,
    [ValidateRange(12, 512)][int]$Ncv = 80,
    [switch]$Census,
    [string]$Output = ''
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

if (($Sector -eq '00p' -and $Ell -ne 0) -or ($Sector -eq '00m' -and $Ell -ne 1)) {
    throw 'The linear penalty pilot supports only the minimal angular momentum: 00p/L=0 or 00m/L=1.'
}
if ($SolveStates -lt ($Nev + 1)) { throw 'SolveStates must include at least one oversolve-tail state.' }
if ($Ncv -lt ($SolveStates + 2)) { throw 'Ncv must be at least SolveStates+2.' }
if (($Backend -eq 'cuda') -and ($N -ge 7) -and ($Nev -le 8) -and
    (($SolveStates -lt 16) -or ($Ncv -lt 80))) {
    throw 'The validated N>=7 CUDA eight-state fast path requires SolveStates>=16 and Ncv>=80.'
}

$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$julia = [System.IO.Path]::GetFullPath((Join-Path (Split-Path -Parent $root) 'fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'))
$depot = Join-Path $root '.julia-depot'
$script = Join-Path $root 'scripts\run_exact_l_o5_penalty.jl'
$runId = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')
$out = if ([string]::IsNullOrWhiteSpace($Output)) {
    Join-Path $root (Join-Path 'results\exact-l-penalty' $runId)
} elseif ([System.IO.Path]::IsPathRooted($Output)) {
    [System.IO.Path]::GetFullPath($Output)
} else {
    [System.IO.Path]::GetFullPath((Join-Path $root $Output))
}

if (Test-Path -LiteralPath $out) {
    if (@(Get-ChildItem -Force -LiteralPath $out).Count -ne 0) {
        throw "Output directory must be empty: $out"
    }
} else {
    New-Item -ItemType Directory -Path $out | Out-Null
}

$stdout = Join-Path $out 'run.stdout.log'
$stderr = Join-Path $out 'run.stderr.log'
$telemetryPath = Join-Path $out 'gpu_telemetry.json'
$env:JULIA_DEPOT_PATH = $depot
$env:JULIA_LOAD_PATH = '@;@stdlib'
$env:JULIA_NUM_THREADS = '1'
$env:CUDA_VISIBLE_DEVICES = '0'
$args = @(
    '-g0', '--startup-file=no', '--history-file=no', "`"--project=$root`"", "`"$script`"",
    '--N', [string]$N, '--sector', $Sector, '--ell', [string]$Ell, '--nev', [string]$Nev,
    '--backend', $Backend, '--penalty', [string]$Penalty,
    '--solve-states', [string]$SolveStates, '--ncv', [string]$Ncv,
    '--census', $Census.IsPresent.ToString().ToLowerInvariant(),
    '--output', "`"$out`""
)

$samples = [System.Collections.Generic.List[object]]::new()
$processSamples = [System.Collections.Generic.List[object]]::new()
$cpuPeakWorkingSetBytes = [int64]0
$cpuPeakPagedMemoryBytes = [int64]0
$cpuPeakVirtualMemoryBytes = [int64]0
$baseline = $null
if ($Backend -eq 'cuda') {
    $line = @(& nvidia-smi.exe '--query-gpu=index,uuid,memory.total,memory.used,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0')
    if ($LASTEXITCODE -ne 0 -or $line.Count -ne 1) { throw 'Could not obtain the CUDA baseline.' }
    $parts = @($line[0].Split(',') | ForEach-Object { $_.Trim() })
    $baseline = [ordered]@{ timestamp_utc=(Get-Date).ToUniversalTime().ToString('o'); index=[int]$parts[0]; uuid=$parts[1]; total_mib=[int]$parts[2]; used_mib=[int]$parts[3]; utilization_percent=[int]$parts[4] }
}

$processStartedUtc = (Get-Date).ToUniversalTime()
$wallWatch = [System.Diagnostics.Stopwatch]::StartNew()
$process = Start-Process -FilePath $julia -ArgumentList $args -WorkingDirectory $root `
    -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
while (-not $process.HasExited) {
    $process.Refresh()
    $cpuPeakWorkingSetBytes = [math]::Max($cpuPeakWorkingSetBytes, $process.WorkingSet64)
    $cpuPeakPagedMemoryBytes = [math]::Max($cpuPeakPagedMemoryBytes, $process.PagedMemorySize64)
    $cpuPeakVirtualMemoryBytes = [math]::Max($cpuPeakVirtualMemoryBytes, $process.VirtualMemorySize64)
    if ($Backend -eq 'cuda') {
        $line = @(& nvidia-smi.exe '--query-gpu=index,uuid,memory.total,memory.used,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0')
        if ($LASTEXITCODE -eq 0 -and $line.Count -eq 1) {
            $parts = @($line[0].Split(',') | ForEach-Object { $_.Trim() })
            $samples.Add([pscustomobject][ordered]@{ timestamp_utc=(Get-Date).ToUniversalTime().ToString('o'); index=[int]$parts[0]; uuid=$parts[1]; total_mib=[int]$parts[2]; used_mib=[int]$parts[3]; utilization_percent=[int]$parts[4] })
        }
        $processLines = @(& nvidia-smi.exe '--query-compute-apps=pid,gpu_uuid,used_memory' '--format=csv,noheader,nounits')
        if ($LASTEXITCODE -eq 0) {
            foreach ($processLine in $processLines) {
                $processParts = @($processLine.Split(',') | ForEach-Object { $_.Trim() })
                $samplePid = 0
                $sampleMemory = 0
                if (($processParts.Count -eq 3) -and
                    [int]::TryParse($processParts[0], [ref]$samplePid) -and
                    [int]::TryParse($processParts[2], [ref]$sampleMemory) -and
                    ($samplePid -eq $process.Id)) {
                    $processSamples.Add([pscustomobject][ordered]@{ timestamp_utc=(Get-Date).ToUniversalTime().ToString('o'); pid=$samplePid; uuid=$processParts[1]; used_mib=$sampleMemory })
                }
            }
        }
    }
    Start-Sleep -Milliseconds 200
    $process.Refresh()
}
$process.WaitForExit()
$process.Refresh()
$wallWatch.Stop()
$processFinishedUtc = (Get-Date).ToUniversalTime()
Get-Content -LiteralPath $stdout
Get-Content -LiteralPath $stderr | ForEach-Object { [Console]::Error.WriteLine($_) }

if ($Backend -eq 'cuda') {
    $peak = if ($samples.Count -gt 0) { ($samples | Measure-Object -Property used_mib -Maximum).Maximum } else { $null }
    $processPeak = if ($processSamples.Count -gt 0) { ($processSamples | Measure-Object -Property used_mib -Maximum).Maximum } else { $null }
    [ordered]@{
        schema_version = 'o5-exact-l-penalty-gpu-telemetry-v1'
        baseline = $baseline
        sample_count = $samples.Count
        peak_total_used_mib = $peak
        peak_increment_over_baseline_mib = if ($null -eq $peak) { $null } else { [math]::Max(0, $peak - $baseline.used_mib) }
        julia_pid = $process.Id
        process_sample_count = $processSamples.Count
        peak_julia_process_used_mib = $processPeak
        process_started_utc = $processStartedUtc.ToString('o')
        process_finished_utc = $processFinishedUtc.ToString('o')
        process_wall_seconds = $wallWatch.Elapsed.TotalSeconds
        process_peak_working_set_bytes = $cpuPeakWorkingSetBytes
        process_peak_paged_memory_bytes = $cpuPeakPagedMemoryBytes
        process_peak_virtual_memory_bytes = $cpuPeakVirtualMemoryBytes
        samples = $samples
        process_samples = $processSamples
    } | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath $telemetryPath -Encoding utf8
}

if ($process.ExitCode -ne 0) { throw "N=$N exact-L penalty calculation failed with exit code $($process.ExitCode)." }
foreach ($required in @('summary.json','exact_l_spectrum.csv')) {
    if (-not (Test-Path -LiteralPath (Join-Path $out $required))) { throw "Missing output artifact: $required" }
}
Write-Host "Done: $out"
