[CmdletBinding()]
param(
    [ValidateSet('old','new')][string]$Mode,
    [ValidateSet(6,7,8)][int]$N,
    [ValidateRange(1,1000000)][int]$Repeats = 5000,
    [Parameter(Mandatory=$true)][string]$OutputDirectory
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$paper = 'E:\CodeXFiles\fuzzy sphere技术学习\outputs\arxiv_2609_11675_impact_study\source\FuzzySphereLDiag-src\FuzzySphereLDiag.jl-main'
$julia = 'E:\CodeXFiles\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
$depot = "$root\.julia-depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
$out = [System.IO.Path]::GetFullPath($OutputDirectory)
if (Test-Path -LiteralPath $out) {
    if (@(Get-ChildItem -Force -LiteralPath $out).Count -ne 0) {
        throw "Output directory must be empty: $out"
    }
} else {
    New-Item -ItemType Directory -Path $out | Out-Null
}

$stdout = Join-Path $out 'run.stdout.log'
$stderr = Join-Path $out 'run.stderr.log'
$result = Join-Path $out 'result.json'
$telemetry = Join-Path $out 'gpu_telemetry.json'
$env:JULIA_DEPOT_PATH = $depot
$env:JULIA_LOAD_PATH = "$root;$paper;@stdlib"
$env:JULIA_NUM_THREADS = '1'
$env:CUDA_VISIBLE_DEVICES = '0'

function Read-GpuSample([int]$TargetPid) {
    $deviceLine = @(& nvidia-smi.exe '--query-gpu=uuid,memory.total,memory.used,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0')
    if ($LASTEXITCODE -ne 0 -or $deviceLine.Count -ne 1) { return $null }
    $parts = @($deviceLine[0].Split(',') | ForEach-Object { $_.Trim() })
    $present = $false
    foreach ($line in @(& nvidia-smi.exe '--query-compute-apps=pid,gpu_uuid' '--format=csv,noheader,nounits')) {
        $fields = @($line.Split(',') | ForEach-Object { $_.Trim() })
        $pidValue = 0
        if ($fields.Count -eq 2 -and [int]::TryParse($fields[0], [ref]$pidValue) -and $pidValue -eq $TargetPid) {
            $present = $true
        }
    }
    return [pscustomobject][ordered]@{
        timestamp_utc = (Get-Date).ToUniversalTime().ToString('o')
        device_uuid = $parts[0]
        total_mib = [double]$parts[1]
        used_mib = [double]$parts[2]
        utilization_percent = [double]$parts[3]
        target_pid = $TargetPid
        target_pid_present = $present
    }
}

$prelaunch = Read-GpuSample 0
if ($null -eq $prelaunch) { throw 'Could not obtain prelaunch GPU sample.' }
$arguments = @(
    '-g0', '--startup-file=no', '--history-file=no', "`"--project=$root`"",
    "`"$(Join-Path $root 'scripts\benchmark_o5_exact_l_field_component.jl')`"",
    "--mode=$Mode", "--N=$N", "--repeats=$Repeats", "`"--output=$result`""
)
$process = Start-Process -FilePath $julia -ArgumentList $arguments -WorkingDirectory $root `
    -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
$samples = [System.Collections.Generic.List[object]]::new()
while (-not $process.HasExited) {
    $sample = Read-GpuSample $process.Id
    if ($null -ne $sample) { $samples.Add($sample) }
    Start-Sleep -Milliseconds 50
    $process.Refresh()
}
$process.WaitForExit()
Get-Content -LiteralPath $stdout
Get-Content -LiteralPath $stderr | ForEach-Object { [Console]::Error.WriteLine($_) }
if ($process.ExitCode -ne 0) { throw "$Mode N=$N failed with exit code $($process.ExitCode)" }
if (-not (Test-Path -LiteralPath $result)) { throw "Missing result: $result" }

$peak = if ($samples.Count -gt 0) {
    ($samples | Measure-Object -Property used_mib -Maximum).Maximum
} else { $null }
$pidCount = @($samples | Where-Object { $_.target_pid_present }).Count
[ordered]@{
    schema_version = 'o5-exact-l-field-gpu-telemetry-v1'
    prelaunch = $prelaunch
    sample_count = $samples.Count
    target_pid_sample_count = $pidCount
    peak_total_used_mib = $peak
    peak_increment_over_prelaunch_mib = if ($null -eq $peak) { $null } else { [math]::Max(0, $peak - $prelaunch.used_mib) }
    samples = $samples
} | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $telemetry -Encoding utf8

Write-Host "Done: $out"
