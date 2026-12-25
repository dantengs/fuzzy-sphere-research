[CmdletBinding()]
param(
    [ValidateSet(6,7,8,9)][int]$N = 6,
    [Parameter(Mandatory=$true)][string]$OutputDirectory
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$paper = 'E:\CodeXFiles\fuzzy sphere技术学习\outputs\arxiv_2609_11675_impact_study\source\FuzzySphereLDiag-src\FuzzySphereLDiag.jl-main'
$julia = 'E:\CodeXFiles\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
$out = [IO.Path]::GetFullPath($OutputDirectory)
if (Test-Path -LiteralPath $out) { if (@(Get-ChildItem -Force -LiteralPath $out).Count) { throw "Output directory must be empty: $out" } } else { New-Item -ItemType Directory -Path $out | Out-Null }
$env:JULIA_DEPOT_PATH = "$root\.julia-depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
$env:JULIA_LOAD_PATH = "$root;$paper;@stdlib"
$env:JULIA_NUM_THREADS = '1'; $env:CUDA_VISIBLE_DEVICES = '0'
$stdout = Join-Path $out 'run.stdout.log'; $stderr = Join-Path $out 'run.stderr.log'
$driver = Join-Path $root 'scripts\run_o5_native_exact_l.jl'
$juliaArgs = "-g0 --startup-file=no --history-file=no `"--project=$root`" `"$driver`" --N=$N `"--output=$out`""
$baselineGpu = @(& nvidia-smi.exe '--query-gpu=uuid,memory.used,memory.total,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0' 2>$null)
$baseline = $null
if ($baselineGpu.Count -eq 1) {
    $g = @($baselineGpu[0].Split(',') | ForEach-Object { $_.Trim() })
    $baseline = [pscustomobject][ordered]@{ timestamp_utc=(Get-Date).ToUniversalTime().ToString('o'); gpu_uuid=$g[0]; gpu_used_mib=[double]$g[1]; gpu_total_mib=[double]$g[2]; gpu_utilization_percent=[double]$g[3] }
}
$wallWatch = [Diagnostics.Stopwatch]::StartNew()
$p = Start-Process -FilePath $julia -ArgumentList $juliaArgs -WorkingDirectory $root -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
$samples = [Collections.Generic.List[object]]::new()
while (-not $p.HasExited) {
    $p.Refresh()
    $gpu = @(& nvidia-smi.exe '--query-gpu=uuid,memory.used,memory.total,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0' 2>$null)
    if ($gpu.Count -eq 1) {
        $g = @($gpu[0].Split(',') | ForEach-Object { $_.Trim() })
        $samples.Add([pscustomobject][ordered]@{ timestamp_utc=(Get-Date).ToUniversalTime().ToString('o'); pid=$p.Id; gpu_uuid=$g[0]; gpu_used_mib=[double]$g[1]; gpu_total_mib=[double]$g[2]; gpu_utilization_percent=[double]$g[3]; cpu_working_set_bytes=$p.WorkingSet64 })
    }
    Start-Sleep -Milliseconds 100
}
$p.WaitForExit()
$wallWatch.Stop()
$peakCpu = if ($samples.Count) { ($samples | Measure-Object -Property cpu_working_set_bytes -Maximum).Maximum } else { $null }
$peakGpu = if ($samples.Count) { ($samples | Measure-Object -Property gpu_used_mib -Maximum).Maximum } else { $null }
$peakIncrement = if (($null -ne $peakGpu) -and ($null -ne $baseline)) { [math]::Max(0, $peakGpu - $baseline.gpu_used_mib) } else { $null }
[pscustomobject][ordered]@{ schema_version='o5-native-exact-l-external-telemetry-v1'; pid=$p.Id; exit_code=$p.ExitCode; baseline=$baseline; samples=$samples; peak_cpu_working_set_bytes=$peakCpu; peak_gpu_used_mib=$peakGpu; peak_gpu_increment_over_baseline_mib=$peakIncrement; process_wall_seconds=$wallWatch.Elapsed.TotalSeconds; sample_interval_ms=100 } | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $out 'external_telemetry.json') -Encoding utf8
Get-Content -LiteralPath $stdout
Get-Content -LiteralPath $stderr | ForEach-Object { [Console]::Error.WriteLine($_) }
if ($p.ExitCode -ne 0) { throw "native exact-L N=$N failed: exit $($p.ExitCode)" }
