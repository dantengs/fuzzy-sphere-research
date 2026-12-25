[CmdletBinding()]
param(
    [ValidateRange(1, 20)]
    [int]$Sector = 1,
    [switch]$AllSectors,
    [ValidateRange(4, 50)]
    [int]$States = 50,
    [ValidateRange(1, 32)]
    [int]$Threads = 16,
    [ValidateRange(8, 40)]
    [double]$MaximumProcessGiB = 28,
    [ValidateRange(10, 600)]
    [int]$TimeoutMinutesPerSector = 180,
    [ValidateRange(8, 64)]
    [double]$MinimumFreeGiB = 24,
    [string]$RunRoot = "",
    [switch]$DryRun
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$analysisDir = $PSScriptRoot
$projectDir = Split-Path -Parent $analysisDir
$workspaceDir = Split-Path -Parent $projectDir
$juliaExe = Join-Path $workspaceDir ".runtime\julia-1.10.12\bin\julia.exe"
$depotPath = Join-Path $workspaceDir ".julia-depot"
$workerScript = Join-Path $analysisDir "so5_dqcp_sector_task.jl"
$mergeScript = Join-Path $analysisDir "merge_so5_dqcp_sectors.py"
$pythonExe = "C:\Users\researcher\AppData\Local\Programs\Python\Python314\python.exe"
$manifestPath = Join-Path $projectDir "Manifest.toml"
$stamp = Get-Date -Format "yyyyMMddTHHmmss"

if ([string]::IsNullOrWhiteSpace($RunRoot)) {
    $RunRoot = Join-Path $analysisDir ("local_runs\{0}_n9_spectrum" -f $stamp)
}
$RunRoot = [System.IO.Path]::GetFullPath($RunRoot)
$sectorDir = Join-Path $RunRoot "sectors"

foreach ($path in @($juliaExe, $workerScript, $mergeScript, $pythonExe, $manifestPath)) {
    if (-not (Test-Path -LiteralPath $path -PathType Leaf)) {
        throw "Required file not found: $path"
    }
}
if (-not (Test-Path -LiteralPath $depotPath -PathType Container)) {
    throw "Locked Julia depot not found: $depotPath"
}

function Get-AvailableMemoryGiB {
    try {
        Add-Type -AssemblyName Microsoft.VisualBasic -ErrorAction Stop
        $info = [Microsoft.VisualBasic.Devices.ComputerInfo]::new()
        return [math]::Round($info.AvailablePhysicalMemory / 1GB, 3)
    } catch {
        $probe = & $juliaExe --startup-file=no -e 'print(Sys.free_memory()/2.0^30)'
        if ($LASTEXITCODE -ne 0) { throw "Cannot determine available memory." }
        return [double]$probe
    }
}

function Get-Sha256Hex {
    param([string]$Path)
    $stream = [System.IO.File]::OpenRead($Path)
    try {
        $sha = [System.Security.Cryptography.SHA256]::Create()
        try {
            return ([System.BitConverter]::ToString($sha.ComputeHash($stream))).Replace("-", "").ToLowerInvariant()
        } finally {
            $sha.Dispose()
        }
    } finally {
        $stream.Dispose()
    }
}

function Invoke-GuardedSector {
    param([int]$Index)

    $label = "sector_{0:d2}" -f $Index
    $csvPath = Join-Path $sectorDir "$label.csv"
    if (Test-Path -LiteralPath $csvPath -PathType Leaf) {
        $lineCount = (Get-Content -LiteralPath $csvPath | Measure-Object -Line).Lines
        if ($lineCount -eq ($States + 1)) {
            Write-Host "SKIP: $label already has $States rows."
            return
        }
        throw "Existing incomplete/incompatible sector artifact: $csvPath"
    }

    $availableGiB = Get-AvailableMemoryGiB
    if ($availableGiB -lt $MinimumFreeGiB) {
        throw ("Memory gate rejected {0}: available {1:N2} GiB < required {2:N2} GiB." -f $label, $availableGiB, $MinimumFreeGiB)
    }

    $stdout = Join-Path $RunRoot "$label.stdout.log"
    $stderr = Join-Path $RunRoot "$label.stderr.log"
    $arguments = @(
        "--startup-file=no",
        "--project=$projectDir",
        $workerScript,
        "--nm=9",
        "--states=$States",
        "--v0=-0.9150",
        "--sector-index=$Index",
        "--num-th=$Threads",
        "--eig-tol=1e-8",
        "--ncv=110",
        "--outdir=$sectorDir"
    )

    $psi = [System.Diagnostics.ProcessStartInfo]::new()
    $psi.FileName = $juliaExe
    $psi.UseShellExecute = $false
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError = $true
    $psi.Environment["JULIA_DEPOT_PATH"] = (Resolve-Path -LiteralPath $depotPath).Path
    $psi.Environment["JULIA_PKG_OFFLINE"] = "true"
    $psi.Environment["JULIA_NUM_THREADS"] = "1"
    $psi.Environment["OPENBLAS_NUM_THREADS"] = "1"
    $psi.Environment["OMP_NUM_THREADS"] = [string]$Threads
    $psi.Environment["OMP_DYNAMIC"] = "FALSE"
    foreach ($argument in $arguments) { [void]$psi.ArgumentList.Add($argument) }

    $process = [System.Diagnostics.Process]::new()
    $process.StartInfo = $psi
    if (-not $process.Start()) { throw "Failed to start Julia for $label" }
    $outTask = $process.StandardOutput.ReadToEndAsync()
    $errTask = $process.StandardError.ReadToEndAsync()
    $watch = [System.Diagnostics.Stopwatch]::StartNew()
    $peakBytes = [int64]0
    $termination = "completed"

    while (-not $process.HasExited) {
        Start-Sleep -Seconds 1
        $process.Refresh()
        $peakBytes = [math]::Max($peakBytes, [int64]$process.WorkingSet64)
        if ($process.WorkingSet64 -gt ($MaximumProcessGiB * 1GB)) {
            $termination = "memory_cap_exceeded"
            Stop-Process -Id $process.Id -Force
            break
        }
        if ($watch.Elapsed.TotalMinutes -gt $TimeoutMinutesPerSector) {
            $termination = "timeout"
            Stop-Process -Id $process.Id -Force
            break
        }
    }
    $process.WaitForExit()
    $watch.Stop()
    [System.IO.File]::WriteAllText($stdout, $outTask.GetAwaiter().GetResult())
    [System.IO.File]::WriteAllText($stderr, $errTask.GetAwaiter().GetResult())
    [ordered]@{
        sector = $Index
        exit_code = $process.ExitCode
        termination = $termination
        wall_seconds = [math]::Round($watch.Elapsed.TotalSeconds, 3)
        peak_working_set_gib = [math]::Round($peakBytes / 1GB, 3)
        observed_free_gib_at_start = $availableGiB
        states = $States
        threads = $Threads
        v0 = -0.9150
        stdout = $stdout
        stderr = $stderr
        arguments = $arguments
    } | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $RunRoot "$label.json") -Encoding utf8

    if ($termination -ne "completed") { throw "$label stopped: $termination" }
    if ($process.ExitCode -ne 0) { throw "$label failed with exit code $($process.ExitCode). See $stderr" }
    Write-Host ("PASS: {0}, wall={1:N1}s, peak={2:N3} GiB" -f $label, $watch.Elapsed.TotalSeconds, ($peakBytes / 1GB))
}

$sectorIndices = if ($AllSectors) { 1..20 } else { @($Sector) }
$metadata = [ordered]@{
    model_id = "so5_dqcp_sp4_half_filled"
    nm = 9
    v0 = -0.9150
    states_per_sector = $States
    threads = $Threads
    sectors_requested = @($sectorIndices)
    maximum_process_gib = $MaximumProcessGiB
    timeout_minutes_per_sector = $TimeoutMinutesPerSector
    minimum_free_gib = $MinimumFreeGiB
    total_memory_gib = [math]::Round(([double](& $juliaExe --startup-file=no -e 'print(Sys.total_memory()/2.0^30)')), 3)
    initial_free_memory_gib = Get-AvailableMemoryGiB
    julia_version = ((& $juliaExe --version 2>&1 | Out-String).Trim())
    manifest_sha256 = Get-Sha256Hex -Path $manifestPath
    run_root = $RunRoot
}

if ($DryRun) {
    $metadata | ConvertTo-Json -Depth 4
    Write-Host "Dry run passed; no output directory was created."
    exit 0
}

New-Item -ItemType Directory -Path $sectorDir -Force | Out-Null
$metadata | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $RunRoot "run_metadata.json") -Encoding utf8

foreach ($index in $sectorIndices) { Invoke-GuardedSector -Index $index }

if ($AllSectors) {
    $outPath = Join-Path $RunRoot "so5_nm9_full_spectrum.csv"
    & $pythonExe -B $mergeScript $sectorDir --expected-sectors=20 --out=$outPath
    if ($LASTEXITCODE -ne 0) { throw "N=9 sector merge failed." }
    Write-Host "PASS: N=9 full local spectrum merged to $outPath"
} else {
    Write-Host "Checkpoint complete. Re-run with the same -RunRoot and -AllSectors to resume all sectors."
}
