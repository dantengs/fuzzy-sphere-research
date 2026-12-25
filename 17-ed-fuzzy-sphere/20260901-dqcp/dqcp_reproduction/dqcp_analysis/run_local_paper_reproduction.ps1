[CmdletBinding()]
param(
    [ValidateSet("smoke", "spectrum", "ope-block")]
    [string]$Mode = "smoke",
    [ValidateRange(3, 8)]
    [int]$Nm = 4,
    [ValidateRange(4, 24)]
    [int]$States = 8,
    [ValidateRange(1, 16)]
    [int]$Threads = 1,
    [ValidateSet("zero", "sector", "merge", "all")]
    [string]$Stage = "all",
    [string]$Julia = "",
    [string]$JuliaDepot = "",
    [double]$AvailableMemoryGiB = 0,
    [string]$RunRoot = "",
    [switch]$DryRun
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"
$analysisDir = $PSScriptRoot
$projectDir = Split-Path -Parent $analysisDir
$workspaceDir = Split-Path -Parent $projectDir
$manifestPath = Join-Path $projectDir "Manifest.toml"
$lockedJulia = Join-Path $workspaceDir ".runtime\julia-1.10.12\bin\julia.exe"
$lockedDepot = Join-Path $workspaceDir ".julia-depot"
$stamp = Get-Date -Format "yyyyMMddTHHmmss"
if ([string]::IsNullOrWhiteSpace($RunRoot)) {
    $RunRoot = Join-Path $analysisDir ("local_runs\{0}_n{1}_{2}" -f $stamp, $Nm, $Mode)
}

# Conservative hard caps. N=5 and N=7 have no measured local peak RSS.
$gates = @{
    3 = @{ MinimumFreeGiB = 4.0; MaxProcessGiB = 2.0; TimeoutMinutes = 10 }
    4 = @{ MinimumFreeGiB = 4.0; MaxProcessGiB = 2.0; TimeoutMinutes = 10 }
    5 = @{ MinimumFreeGiB = 8.0; MaxProcessGiB = 4.0; TimeoutMinutes = 20 }
    6 = @{ MinimumFreeGiB = 8.0; MaxProcessGiB = 4.0; TimeoutMinutes = 30 }
    7 = @{ MinimumFreeGiB = 12.0; MaxProcessGiB = 8.0; TimeoutMinutes = 45 }
    8 = @{ MinimumFreeGiB = 16.0; MaxProcessGiB = 12.0; TimeoutMinutes = 90 }
}

function Get-AvailableMemoryGiB {
    param([double]$OverrideGiB)
    if ($OverrideGiB -gt 0) { return $OverrideGiB }
    try {
        $os = Get-CimInstance -ClassName Win32_OperatingSystem -ErrorAction Stop
        return [math]::Round($os.FreePhysicalMemory / 1MB, 3)
    } catch {
        try {
            Add-Type -AssemblyName Microsoft.VisualBasic -ErrorAction Stop
            $info = [Microsoft.VisualBasic.Devices.ComputerInfo]::new()
            return [math]::Round($info.AvailablePhysicalMemory / 1GB, 3)
        } catch {
            throw "Cannot determine available RAM. Re-run with -AvailableMemoryGiB <measured value>."
        }
    }
}

function Resolve-Julia {
    param([string]$RequestedJulia)
    if (-not [string]::IsNullOrWhiteSpace($RequestedJulia)) {
        if (-not (Test-Path -LiteralPath $RequestedJulia -PathType Leaf)) {
            throw "Julia executable not found: $RequestedJulia"
        }
        return (Resolve-Path -LiteralPath $RequestedJulia).Path
    }
    if (Test-Path -LiteralPath $lockedJulia -PathType Leaf) {
        return (Resolve-Path -LiteralPath $lockedJulia).Path
    }
    $candidate = Get-Command julia -ErrorAction SilentlyContinue
    if ($null -eq $candidate) {
        throw "No Julia executable found. Supply -Julia C:\path\to\julia.exe; this harness never installs Julia."
    }
    return $candidate.Source
}

function Invoke-GuardedJulia {
    param(
        [string]$Label, [string[]]$Arguments, [string]$JuliaExe,
        [double]$MaximumGiB, [int]$MaximumMinutes, [string]$LogDirectory
    )
    $stdout = Join-Path $LogDirectory "$Label.stdout.log"
    $stderr = Join-Path $LogDirectory "$Label.stderr.log"
    $psi = [System.Diagnostics.ProcessStartInfo]::new()
    $psi.FileName = $JuliaExe
    $psi.UseShellExecute = $false
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError = $true
    foreach ($argument in $Arguments) { [void]$psi.ArgumentList.Add($argument) }

    $process = [System.Diagnostics.Process]::new()
    $process.StartInfo = $psi
    if (-not $process.Start()) { throw "Failed to start Julia process for $Label" }
    $outTask = $process.StandardOutput.ReadToEndAsync()
    $errTask = $process.StandardError.ReadToEndAsync()
    $watch = [System.Diagnostics.Stopwatch]::StartNew()
    $peakBytes = [int64]0
    $termination = "completed"

    while (-not $process.HasExited) {
        Start-Sleep -Seconds 1
        $process.Refresh()
        $peakBytes = [math]::Max($peakBytes, [int64]$process.WorkingSet64)
        if ($process.WorkingSet64 -gt ($MaximumGiB * 1GB)) {
            $termination = "memory_cap_exceeded"
            Stop-Process -Id $process.Id -Force
            break
        }
        if ($watch.Elapsed.TotalMinutes -gt $MaximumMinutes) {
            $termination = "timeout"
            Stop-Process -Id $process.Id -Force
            break
        }
    }
    $process.WaitForExit()
    $watch.Stop()
    [System.IO.File]::WriteAllText($stdout, $outTask.GetAwaiter().GetResult())
    [System.IO.File]::WriteAllText($stderr, $errTask.GetAwaiter().GetResult())
    $record = [ordered]@{
        label = $Label; exit_code = $process.ExitCode; termination = $termination
        wall_seconds = [math]::Round($watch.Elapsed.TotalSeconds, 3)
        peak_working_set_gib = [math]::Round($peakBytes / 1GB, 3)
        stdout = $stdout; stderr = $stderr; arguments = $Arguments
    }
    $record | ConvertTo-Json -Depth 3 | Set-Content -LiteralPath (Join-Path $LogDirectory "$Label.json") -Encoding utf8
    if ($termination -ne "completed") { throw "$Label stopped: $termination. See $stderr" }
    if ($process.ExitCode -ne 0) { throw "$Label failed with exit code $($process.ExitCode). See $stderr" }
}

if ($Nm -gt 8) { throw "Hard safety limit: N=9 and N=10 are forbidden by this harness." }
if ($Mode -eq "smoke" -and $Nm -ne 4) { throw "Smoke mode is intentionally fixed at N=4." }
if ($Mode -ne "smoke" -and $Nm -lt 5) {
    throw "Production modes require N=5..8. Only the fixed N=4 smoke test is allowed below that range."
}
if (-not (Test-Path -LiteralPath $manifestPath -PathType Leaf)) { throw "Missing lockfile: $manifestPath" }

$gate = $gates[$Nm]
$availableGiB = Get-AvailableMemoryGiB -OverrideGiB $AvailableMemoryGiB
if ($availableGiB -lt $gate.MinimumFreeGiB) {
    throw ("Memory gate rejected N={0}: available {1:N2} GiB < required {2:N2} GiB." -f $Nm, $availableGiB, $gate.MinimumFreeGiB)
}
$juliaExe = Resolve-Julia -RequestedJulia $Julia
$depotPath = if ([string]::IsNullOrWhiteSpace($JuliaDepot)) { $lockedDepot } else { $JuliaDepot }
if (-not (Test-Path -LiteralPath $depotPath -PathType Container)) {
    throw "Locked Julia depot not found: $depotPath"
}
$depotPath = (Resolve-Path -LiteralPath $depotPath).Path
$env:JULIA_DEPOT_PATH = $depotPath
$env:JULIA_PKG_OFFLINE = "true"
$juliaVersion = (& $juliaExe --version 2>&1 | Out-String).Trim()
if ($LASTEXITCODE -ne 0) { throw "Unable to query Julia version from $juliaExe" }
if ($juliaVersion -notmatch "julia version 1\.10\.12") {
    throw "Locked environment requires Julia 1.10.12; detected '$juliaVersion'."
}

$metadata = [ordered]@{
    mode = $Mode; nm = $Nm; states = $States; threads = $Threads; stage = $Stage
    julia_executable = $juliaExe; julia_version = $juliaVersion
    julia_depot = $depotPath
    manifest_sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $manifestPath).Hash.ToLowerInvariant()
    manifest_julia_version = "1.10.12"; fuzzified_version = "1.3.0"; fuzzified_jll_version = "1.2.4+0"
    minimum_free_gib = $gate.MinimumFreeGiB; observed_free_gib = $availableGiB
    maximum_process_gib = $gate.MaxProcessGiB; timeout_minutes = $gate.TimeoutMinutes
    run_root = $RunRoot
}
if ($DryRun) {
    $metadata | ConvertTo-Json -Depth 3
    Write-Host "Dry run passed: no Julia computation or output directory was created."
    exit 0
}

New-Item -ItemType Directory -Path $RunRoot -Force | Out-Null
$metadata | ConvertTo-Json -Depth 3 | Set-Content -LiteralPath (Join-Path $RunRoot "run_metadata.json") -Encoding utf8
$env:JULIA_NUM_THREADS = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = [string]$Threads
$common = @("--startup-file=no", "--project=$projectDir")

if ($Mode -eq "smoke") {
    $out = Join-Path $RunRoot "so5_dqcp_ope_nm4_smoke.csv"
    $args = $common + @((Join-Path $analysisDir "so5_dqcp_ope.jl"), "--nm=4", "--states=8", "--num-th=1", "--v0=-0.8617", "--out=$out")
    Invoke-GuardedJulia -Label "n4_smoke" -Arguments $args -JuliaExe $juliaExe -MaximumGiB $gate.MaxProcessGiB -MaximumMinutes $gate.TimeoutMinutes -LogDirectory $RunRoot
} elseif ($Mode -eq "spectrum") {
    $v0 = @{ 5 = "-0.86429"; 6 = "-0.8617"; 7 = "-0.8717"; 8 = "-0.8904" }[$Nm]
    $out = Join-Path $RunRoot ("so5_nm{0}_spectrum.csv" -f $Nm)
    $args = $common + @((Join-Path $projectDir "src\so5_dqcp_spectrum.jl"), "--nm=$Nm", "--states=$States", "--num-th=$Threads", "--v0=$v0", "--calibrate=current", "--out=$out")
    Invoke-GuardedJulia -Label ("n{0}_spectrum" -f $Nm) -Arguments $args -JuliaExe $juliaExe -MaximumGiB $gate.MaxProcessGiB -MaximumMinutes $gate.TimeoutMinutes -LogDirectory $RunRoot
} else {
    $outDir = Join-Path $RunRoot "ope_block"
    $stages = if ($Stage -eq "all") { @("zero") + (1..8 | ForEach-Object { "sector:$_" }) + @("merge") } elseif ($Stage -eq "sector") { @("sector:1") } else { @($Stage) }
    foreach ($item in $stages) {
        $parts = $item -split ":", 2
        $stageName = $parts[0]
        $sector = if ($parts.Count -gt 1) { $parts[1] } else { $null }
        $args = $common + @((Join-Path $analysisDir "so5_dqcp_ope_block.jl"), "--stage=$stageName", "--nm=$Nm", "--states=$States", "--num-th=$Threads", "--outdir=$outDir")
        if ($null -ne $sector) { $args += "--sector-index=$sector" }
        Invoke-GuardedJulia -Label ("n{0}_ope_{1}" -f $Nm, $item.Replace(":", "_")) -Arguments $args -JuliaExe $juliaExe -MaximumGiB $gate.MaxProcessGiB -MaximumMinutes $gate.TimeoutMinutes -LogDirectory $RunRoot
    }
}

Write-Host "PASS: N=$Nm $Mode completed within the local safety gate."
Write-Host "Artifacts and logs: $RunRoot"
