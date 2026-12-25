[CmdletBinding()]
param(
    [ValidateSet(6,7,8)][int]$N = 6,
    [ValidateSet('1.10.12','1.11.7')][string]$JuliaVersion,
    [ValidateSet('yes','existing','no')][string]$CompiledModules = 'yes',
    [Parameter(Mandatory=$true)][string]$OutputDirectory
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$paper = 'E:\CodeXFiles\fuzzy sphere技术学习\outputs\arxiv_2609_11675_impact_study\source\FuzzySphereLDiag-src\FuzzySphereLDiag.jl-main'
$juliaByVersion = @{
    '1.10.12' = 'E:\CodeXFiles\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
    '1.11.7'  = 'E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe'
}
$projectByVersion = @{
    '1.10.12' = $root
    '1.11.7'  = Join-Path $root 'environments\julia-1.11-gpu'
}
$depotByVersion = @{
    '1.10.12' = "$root\.julia-depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
    '1.11.7'  = "E:\CodeXFiles\O5 vector model fuzzy sphere\.julia-depot-111-gpu;$root\.julia-depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
}
$julia = $juliaByVersion[$JuliaVersion]
$project = $projectByVersion[$JuliaVersion]
if (-not (Test-Path -LiteralPath $julia)) { throw "Julia executable not found: $julia" }
if (-not (Test-Path -LiteralPath $project)) { throw "Julia project not found: $project" }
if (($JuliaVersion -eq '1.10.12') -and ($CompiledModules -eq 'existing')) {
    throw "Julia 1.10.12 supports only --compiled-modules=yes|no"
}

$out = [IO.Path]::GetFullPath($OutputDirectory)
if (Test-Path -LiteralPath $out) {
    if (@(Get-ChildItem -Force -LiteralPath $out).Count) {
        throw "Output directory must be empty: $out"
    }
} else {
    New-Item -ItemType Directory -Path $out | Out-Null
}

# Julia 1.11 uses an isolated ASCII-path cache depot and a pinned environment.
# The bootstrap installs the repository's narrow Windows compilecache transport
# workaround and builds dependencies in topological order before the timed run.
$env:JULIA_DEPOT_PATH = $depotByVersion[$JuliaVersion]
$env:JULIA_LOAD_PATH = "$project;$paper;@stdlib"
$env:JULIA_NUM_THREADS = '1'
$env:CUDA_VISIBLE_DEVICES = '0'
$stdout = Join-Path $out 'run.stdout.log'
$stderr = Join-Path $out 'run.stderr.log'
$driver = Join-Path $root 'scripts\run_o5_native_exact_l.jl'
$gpuModule = Join-Path $root 'scripts\O5NativeExactLFullGPU.jl'
$precompileExitCode = $null
if (($JuliaVersion -eq '1.11.7') -and ($CompiledModules -eq 'yes')) {
    $bootstrap = Join-Path $root 'scripts\bootstrap_julia111_windows_precompile.jl'
    $precompileStdout = Join-Path $out 'precompile.stdout.log'
    $precompileStderr = Join-Path $out 'precompile.stderr.log'
    $precompileArgs = "--compiled-modules=yes --startup-file=no --history-file=no `"--project=$project`" `"$bootstrap`" CUDA KrylovKit FuzzifiED FuzzySphereLDiag"
    $precompileProcess = Start-Process -FilePath $julia -ArgumentList $precompileArgs -WorkingDirectory $root -RedirectStandardOutput $precompileStdout -RedirectStandardError $precompileStderr -PassThru -Wait -WindowStyle Hidden
    $precompileExitCode = $precompileProcess.ExitCode
    if ($precompileExitCode -ne 0) {
        Get-Content -LiteralPath $precompileStdout
        Get-Content -LiteralPath $precompileStderr | ForEach-Object { [Console]::Error.WriteLine($_) }
        throw "Julia 1.11.7 dependency bootstrap failed: exit $precompileExitCode"
    }
}
$juliaArgs = "-g0 --compiled-modules=$CompiledModules --startup-file=no --history-file=no `"--project=$project`" `"$driver`" --N=$N `"--output=$out`""

$baselineGpu = @(& nvidia-smi.exe '--query-gpu=uuid,memory.used,memory.total,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0' 2>$null)
$baseline = $null
if ($baselineGpu.Count -eq 1) {
    $g = @($baselineGpu[0].Split(',') | ForEach-Object { $_.Trim() })
    $baseline = [pscustomobject][ordered]@{
        timestamp_utc = (Get-Date).ToUniversalTime().ToString('o')
        gpu_uuid = $g[0]
        gpu_used_mib = [double]$g[1]
        gpu_total_mib = [double]$g[2]
        gpu_utilization_percent = [double]$g[3]
    }
}

$startedUtc = (Get-Date).ToUniversalTime().ToString('o')
$wallWatch = [Diagnostics.Stopwatch]::StartNew()
$process = Start-Process -FilePath $julia -ArgumentList $juliaArgs -WorkingDirectory $root -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
$samples = [Collections.Generic.List[object]]::new()
while (-not $process.HasExited) {
    $process.Refresh()
    $gpu = @(& nvidia-smi.exe '--query-gpu=uuid,memory.used,memory.total,utilization.gpu' '--format=csv,noheader,nounits' '-i' '0' 2>$null)
    if ($gpu.Count -eq 1) {
        $g = @($gpu[0].Split(',') | ForEach-Object { $_.Trim() })
        $samples.Add([pscustomobject][ordered]@{
            timestamp_utc = (Get-Date).ToUniversalTime().ToString('o')
            pid = $process.Id
            gpu_uuid = $g[0]
            gpu_used_mib = [double]$g[1]
            gpu_total_mib = [double]$g[2]
            gpu_utilization_percent = [double]$g[3]
            cpu_working_set_bytes = $process.WorkingSet64
        })
    }
    Start-Sleep -Milliseconds 100
}
$process.WaitForExit()
$wallWatch.Stop()

$peakCpu = if ($samples.Count) { ($samples | Measure-Object -Property cpu_working_set_bytes -Maximum).Maximum } else { $null }
$peakGpu = if ($samples.Count) { ($samples | Measure-Object -Property gpu_used_mib -Maximum).Maximum } else { $null }
$peakIncrement = if (($null -ne $peakGpu) -and ($null -ne $baseline)) { [math]::Max(0, $peakGpu - $baseline.gpu_used_mib) } else { $null }
[pscustomobject][ordered]@{
    schema_version = 'o5-native-exact-l-runtime-comparison-telemetry-v1'
    julia_version = $JuliaVersion
    compiled_modules = $CompiledModules
    pid = $process.Id
    exit_code = $process.ExitCode
    baseline = $baseline
    samples = $samples
    peak_cpu_working_set_bytes = $peakCpu
    peak_gpu_used_mib = $peakGpu
    peak_gpu_increment_over_baseline_mib = $peakIncrement
    process_wall_seconds = $wallWatch.Elapsed.TotalSeconds
    sample_interval_ms = 100
} | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $out 'external_telemetry.json') -Encoding utf8

$actualVersion = ((& $julia --version 2>&1 | Out-String).Trim() -replace '^julia version\s+', '')
[pscustomobject][ordered]@{
    schema_version = 'o5-native-exact-l-runtime-comparison-run-v1'
    requested_julia_version = $JuliaVersion
    actual_julia_version = $actualVersion
    julia_executable = $julia
    compiled_modules = $CompiledModules
    julia_threads = 1
    cuda_visible_devices = '0'
    N = $N
    started_utc = $startedUtc
    process_wall_seconds = $wallWatch.Elapsed.TotalSeconds
    exit_code = $process.ExitCode
    active_project = $project
    project_sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $project 'Project.toml')).Hash.ToLowerInvariant()
    manifest_sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $project 'Manifest.toml')).Hash.ToLowerInvariant()
    julia_depot_path = $env:JULIA_DEPOT_PATH
    julia_load_path = $env:JULIA_LOAD_PATH
    precompile_exit_code = $precompileExitCode
    driver_path = $driver
    driver_sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $driver).Hash.ToLowerInvariant()
    gpu_module_path = $gpuModule
    gpu_module_sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $gpuModule).Hash.ToLowerInvariant()
    branch = ((& git -C $root branch --show-current 2>$null | Out-String).Trim())
} | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $out 'runtime.json') -Encoding utf8

Get-Content -LiteralPath $stdout
Get-Content -LiteralPath $stderr | ForEach-Object { [Console]::Error.WriteLine($_) }
if ($process.ExitCode -ne 0) { throw "native exact-L Julia $JuliaVersion N=$N failed: exit $($process.ExitCode)" }
