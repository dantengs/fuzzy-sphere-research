[CmdletBinding()]
param(
    [ValidateRange(1, 63)][int]$N = 4,
    [ValidateSet('all','00p','00m','10p','10m','20p','20m','11m')][string]$Sectors = 'all',
    [ValidateRange(1, 4096)][int]$Nev = 8,
    [ValidateSet('cuda','cpu')][string]$Backend = 'cuda',
    [string]$Output = ''
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

if ($N -notin @(4, 6, 7)) { throw "Quick calculator supports only N in {4,6,7} (received N=$N)." }
if (($N -gt 4) -and ($Backend -ne 'cuda')) { throw "N=$N supports only Backend=cuda; dense CPU is restricted to N=4." }
if (($N -eq 7) -and ($Sectors -ne '00m')) { throw "N=7 quick scope is restricted to Sectors=00m." }
if (($N -eq 7) -and ($Nev -gt 128)) { throw "N=7 Nev=$Nev exceeds the accepted fixed solver request of 128 states." }

$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$julia = [System.IO.Path]::GetFullPath((Join-Path (Split-Path -Parent $root) 'fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'))
$depot = Join-Path $root '.julia-depot'
$script = Join-Path $root 'scripts\o5_quick_compute.jl'

if ([string]::IsNullOrWhiteSpace($Output)) {
    $runId = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')
    $out = Join-Path $root (Join-Path 'results\quick' $runId)
} elseif ([System.IO.Path]::IsPathRooted($Output)) {
    $out = [System.IO.Path]::GetFullPath($Output)
} else {
    $out = [System.IO.Path]::GetFullPath((Join-Path $root $Output))
}
if (Test-Path -LiteralPath $out) {
    $item = Get-Item -Force -LiteralPath $out
    if (-not $item.PSIsContainer) { throw "Output path exists and is not a directory: $out" }
    if (@(Get-ChildItem -Force -LiteralPath $out).Count -ne 0) {
        throw "Output directory must be empty to prevent stale-result confusion: $out"
    }
} else {
    New-Item -ItemType Directory -Path $out | Out-Null
}

$stdout = Join-Path $out 'run.stdout.log'
$stderr = Join-Path $out 'run.stderr.log'
$runnerPath = Join-Path $out 'runner.json'
$baselinePath = Join-Path $out 'gpu_baseline.json'
$timeoutSeconds = 30 * 60
$startedUtc = (Get-Date).ToUniversalTime().ToString('o')
$externalUsedBytes = [int64]0
$gpuBaseline = $null
$process = $null
$timer = $null
$timedOut = $false
$sourceHashes = $null
$requestRecord = [ordered]@{ N = $N; sectors = $Sectors; Nev = $Nev; backend = $Backend; output = $out }

try {
    if (-not (Test-Path -LiteralPath $julia)) { throw "Confirmed Julia runtime not found: $julia" }
    if (-not (Test-Path -LiteralPath $depot)) { throw "Project-local Julia depot not found: $depot" }
    if (-not (Test-Path -LiteralPath $script)) { throw "Quick calculator script not found: $script" }
    $sourceHashes = [ordered]@{
        o5_quick_compute_jl = (Get-FileHash -Algorithm SHA256 -LiteralPath $script).Hash.ToLowerInvariant()
        run_o5_quick_ps1 = (Get-FileHash -Algorithm SHA256 -LiteralPath $PSCommandPath).Hash.ToLowerInvariant()
        project_toml = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $root 'Project.toml')).Hash.ToLowerInvariant()
        manifest_toml = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $root 'Manifest.toml')).Hash.ToLowerInvariant()
    }
    $env:JULIA_DEPOT_PATH = $depot
    $env:JULIA_LOAD_PATH = '@;@stdlib'
    $env:JULIA_NUM_THREADS = '1'
    $env:O5_QUICK_WRAPPER_OUTPUT_DIR = $out
    if ($Backend -eq 'cuda') {
        $env:CUDA_VISIBLE_DEVICES = '0'
        $nvidiaSmi = Get-Command 'nvidia-smi.exe' -ErrorAction SilentlyContinue
        if ($null -eq $nvidiaSmi) { throw 'CUDA run rejected: nvidia-smi.exe is required for the fail-closed external-memory preflight.' }
        $gpuLine = @(& $nvidiaSmi.Source '--query-gpu=index,uuid,memory.total,memory.used' '--format=csv,noheader,nounits' '-i' '0')
        if (($LASTEXITCODE -ne 0) -or ($gpuLine.Count -ne 1)) {
            throw "CUDA run rejected: expected exactly one nvidia-smi baseline row for device 0 (exit=$LASTEXITCODE, rows=$($gpuLine.Count))."
        }
        $gpuParts = @($gpuLine[0].Split(',') | ForEach-Object { $_.Trim() })
        if ($gpuParts.Count -ne 4) { throw "CUDA run rejected: malformed nvidia-smi baseline row: $($gpuLine[0])" }
        $totalMiB = [int64]0
        $usedMiB = [int64]0
        if ((-not [int64]::TryParse($gpuParts[2], [ref]$totalMiB)) -or
            (-not [int64]::TryParse($gpuParts[3], [ref]$usedMiB)) -or
            ($totalMiB -le 0) -or ($usedMiB -lt 0)) {
            throw "CUDA run rejected: invalid nvidia-smi memory values: $($gpuLine[0])"
        }
        $externalUsedBytes = [int64]($usedMiB * 1MB)
        $gpuBaseline = [ordered]@{
            source = 'PowerShell wrapper nvidia-smi device-0 sample'
            raw_row = $gpuLine[0]
            executable = $nvidiaSmi.Source
            index = $gpuParts[0]
            uuid = $gpuParts[1]
            total_mib = $totalMiB
            used_mib = $usedMiB
            used_bytes = $externalUsedBytes
            captured_utc = (Get-Date).ToUniversalTime().ToString('o')
        }
        $gpuBaseline | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $baselinePath -Encoding UTF8
        $env:O5_QUICK_GPU_BASELINE_ARTIFACT = $baselinePath
        Write-Host "GPU baseline: index=$($gpuBaseline.index) uuid=$($gpuBaseline.uuid) used=$usedMiB MiB total=$totalMiB MiB"
    } else {
        $env:O5_QUICK_GPU_BASELINE_ARTIFACT = ''
    }

    $juliaArgs = @(
        '-g0',
        '--startup-file=no',
        '--history-file=no',
        "`"--project=$root`"",
        "`"$script`"",
        '--N', [string]$N,
        '--sectors', $Sectors,
        '--nev', [string]$Nev,
        '--backend', $Backend,
        '--output', "`"$out`"",
        '--external-used-bytes', [string]$externalUsedBytes
    )
    $command = "& '$julia' " + ($juliaArgs -join ' ')
    Write-Host "O(5) quick calculation: N=$N sectors=$Sectors Nev=$Nev backend=$Backend"
    Write-Host "Output directory: $out"
    $process = Start-Process -FilePath $julia -ArgumentList $juliaArgs -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
    $timer = [System.Diagnostics.Stopwatch]::StartNew()
    while (-not $process.HasExited) {
        if ($timer.Elapsed.TotalSeconds -ge $timeoutSeconds) {
            $timedOut = $true
            $owned = Get-Process -Id $process.Id -ErrorAction SilentlyContinue
            if ($null -ne $owned) {
                $ownedPath = $owned.Path
                if ((-not [string]::Equals($ownedPath, $julia, [System.StringComparison]::OrdinalIgnoreCase)) -or
                    ($owned.StartTime -ne $process.StartTime)) {
                    throw "Timeout reached, but PID $($process.Id) no longer resolves to the owned Julia process identity; refusing to terminate it."
                }
                $owned.Kill()
                $owned.WaitForExit(10000) | Out-Null
            }
            break
        }
        Start-Sleep -Milliseconds 500
        $process.Refresh()
    }
    $timer.Stop()
    $process.Refresh()
    if (Test-Path -LiteralPath $stdout) { Get-Content -LiteralPath $stdout }
    if (Test-Path -LiteralPath $stderr) {
        Get-Content -LiteralPath $stderr | ForEach-Object { [Console]::Error.WriteLine($_) }
    }
    if ($timedOut) {
        throw "O(5) quick calculation exceeded the 30-minute hard wall and the owned Julia PID was terminated."
    }
    if ($process.ExitCode -ne 0) {
        throw "O(5) quick calculation failed with Julia exit code $($process.ExitCode). No backend fallback was attempted."
    }
    foreach ($required in @('summary.json', 'spectrum.csv')) {
        if (-not (Test-Path -LiteralPath (Join-Path $out $required))) { throw "Successful Julia exit lacks required artifact: $required" }
    }
    $runner = [ordered]@{
        status = 'success'
        started_utc = $startedUtc
        completed_utc = (Get-Date).ToUniversalTime().ToString('o')
        request = $requestRecord
        command = $command
        julia_pid = $process.Id
        exit_code = $process.ExitCode
        elapsed_seconds = $timer.Elapsed.TotalSeconds
        timeout_seconds = $timeoutSeconds
        source_sha256 = $sourceHashes
        gpu_baseline_artifact = if ($Backend -eq 'cuda') { $baselinePath } else { $null }
        gpu_baseline = $gpuBaseline
        stdout_log = $stdout
        stderr_log = $stderr
        fallback_used = $false
    }
    $runner | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath $runnerPath -Encoding UTF8
    Write-Host "Done: $(Join-Path $out 'spectrum.csv')"
    Write-Host "      $(Join-Path $out 'summary.json')"
} catch {
    if ($null -ne $timer -and $timer.IsRunning) { $timer.Stop() }
    $exitCode = if ($null -ne $process -and $process.HasExited) { $process.ExitCode } else { $null }
    $runner = [ordered]@{
        status = 'failed'
        started_utc = $startedUtc
        completed_utc = (Get-Date).ToUniversalTime().ToString('o')
        request = $requestRecord
        error = $_.Exception.Message
        timed_out = $timedOut
        timeout_seconds = $timeoutSeconds
        elapsed_seconds = if ($null -ne $timer) { $timer.Elapsed.TotalSeconds } else { 0.0 }
        julia_pid = if ($null -ne $process) { $process.Id } else { $null }
        exit_code = $exitCode
        source_sha256 = $sourceHashes
        gpu_baseline_artifact = if (Test-Path -LiteralPath $baselinePath) { $baselinePath } else { $null }
        gpu_baseline = $gpuBaseline
        stdout_log = $stdout
        stderr_log = $stderr
        fallback_used = $false
    }
    $runner | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath $runnerPath -Encoding UTF8
    throw
}
