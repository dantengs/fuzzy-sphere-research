[CmdletBinding()]
param(
    [ValidateSet('new', 'old')]
    [string[]]$Methods = @('new', 'old'),
    [ValidateRange(1, 2)]
    [int[]]$Repeats = @(1, 2),
    [ValidateRange(1.0, 60.0)]
    [double]$MaxRssGiB = 34.0,
    [string]$Julia = 'X:\research\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe',
    [string]$SourceRoot = 'X:\research\fuzzy sphere × GPU',
    [string]$PaperRoot = 'X:\research\fuzzy sphere技术学习\outputs\arxiv_2609_11675_impact_study\source\FuzzySphereLDiag-src\FuzzySphereLDiag.jl-main',
    [string]$LocalDepot = 'X:\research\O5 vector model fuzzy sphere\.julia-local-depot',
    [string]$TechnicalDepot = 'X:\research\fuzzy sphere技术学习\.julia-depot',
    [string]$OutputRoot = ''
)

$ErrorActionPreference = 'Stop'
$HarnessRoot = $PSScriptRoot
if ([string]::IsNullOrWhiteSpace($OutputRoot)) {
    $OutputRoot = Join-Path $HarnessRoot 'n9_results'
}

foreach ($required in @(
    $Julia,
    (Join-Path $SourceRoot 'Project.toml'),
    (Join-Path $SourceRoot 'Manifest.toml'),
    (Join-Path $SourceRoot 'scripts\O5Phase1Common.jl'),
    (Join-Path $SourceRoot 'scripts\SafeFuzzifiedCPU.jl'),
    (Join-Path $SourceRoot 'scripts\O5NativeExactLFullCPU.jl'),
    (Join-Path $SourceRoot 'scripts\O5NativeExactLRecoupled.jl'),
    (Join-Path $SourceRoot 'scripts\OldMSchemeExactLOracle.jl'),
    (Join-Path $PaperRoot 'Project.toml'),
    (Join-Path $PaperRoot 'src\FuzzySphereLDiag.jl'),
    (Join-Path $HarnessRoot 'run_case_n9.jl')
)) {
    if (-not (Test-Path -LiteralPath $required -PathType Leaf)) {
        throw "Required input is missing: $required"
    }
}

$runId = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ') + '-n9-local-cpu'
$runRoot = Join-Path ([System.IO.Path]::GetFullPath($OutputRoot)) $runId
if (Test-Path -LiteralPath $runRoot) {
    throw "Refusing to reuse run directory: $runRoot"
}
[void](New-Item -ItemType Directory -Path $runRoot)

$cases = [System.Collections.Generic.List[object]]::new()
foreach ($method in $Methods) {
    foreach ($repeat in $Repeats) {
        $cases.Add([pscustomobject]@{ Method = $method; N = 9; Repeat = $repeat })
    }
}

function Write-JsonFile([string]$Path, $Value) {
    $json = $Value | ConvertTo-Json -Depth 30
    [System.IO.File]::WriteAllText($Path, $json + [Environment]::NewLine,
        [System.Text.UTF8Encoding]::new($false))
}

function Get-Median([double[]]$Values) {
    if ($Values.Count -eq 0) { return [double]::NaN }
    $ordered = @($Values | Sort-Object)
    $middle = [int][Math]::Floor($ordered.Count / 2)
    if (($ordered.Count % 2) -eq 1) { return [double]$ordered[$middle] }
    return ([double]$ordered[$middle - 1] + [double]$ordered[$middle]) / 2.0
}

function Invoke-ColdCase($Case) {
    $methodTag = if ($Case.Method -eq 'old') { 'oldm' } else { 'exactl' }
    $caseId = ('o5_cpu_{0}_n{1}_00p_l0_s16_ncv80_tol1e-8_fp64_r{2}' -f
        $methodTag, $Case.N, $Case.Repeat)
    $caseRoot = Join-Path $runRoot $caseId
    if (Test-Path -LiteralPath $caseRoot) {
        throw "Refusing to reuse case directory: $caseRoot"
    }

    $arguments = @(
        '--startup-file=no',
        '--history-file=no',
        '--compiled-modules=no',
        "--project=$SourceRoot",
        (Join-Path $HarnessRoot 'run_case_n9.jl'),
        '--method', [string]$Case.Method,
        '--N', [string]$Case.N,
        '--repeat', [string]$Case.Repeat,
        '--output', $caseRoot,
        '--source-root', $SourceRoot,
        '--paper-root', $PaperRoot,
        '--harness-root', $HarnessRoot
    )
    $command = '"' + $Julia + '" ' + (($arguments | ForEach-Object {
        if ($_ -match '[\s"]') { '"' + ($_ -replace '"', '\"') + '"' } else { $_ }
    }) -join ' ')

    $memorySamples = Get-Counter '\Memory\Available Bytes',
        '\Memory\Committed Bytes', '\Memory\Commit Limit' |
        Select-Object -ExpandProperty CounterSamples
    [int64]$availableAtStart = ($memorySamples |
        Where-Object { $_.Path -like '*available bytes' }).CookedValue
    [int64]$committedAtStart = ($memorySamples |
        Where-Object { $_.Path -like '*committed bytes' }).CookedValue
    [int64]$commitLimit = ($memorySamples |
        Where-Object { $_.Path -like '*commit limit' }).CookedValue
    [int64]$rssStopBytes = [Math]::Min(
        [int64]($MaxRssGiB * 1GB), [int64](0.80 * $availableAtStart))

    $startInfo = [System.Diagnostics.ProcessStartInfo]::new()
    $startInfo.FileName = $Julia
    $startInfo.WorkingDirectory = $HarnessRoot
    $startInfo.UseShellExecute = $false
    $startInfo.RedirectStandardOutput = $true
    $startInfo.RedirectStandardError = $true
    foreach ($argument in $arguments) { [void]$startInfo.ArgumentList.Add($argument) }
    $sourceDepot = Join-Path $SourceRoot '.julia-depot'
    $startInfo.Environment['JULIA_DEPOT_PATH'] =
        $LocalDepot + ';' + $sourceDepot + ';' + $TechnicalDepot
    $startInfo.Environment['JULIA_LOAD_PATH'] = '@;' + $PaperRoot + ';@stdlib'
    $startInfo.Environment['JULIA_NUM_THREADS'] = '1'
    $startInfo.Environment['OPENBLAS_NUM_THREADS'] = '1'
    $startInfo.Environment['OMP_NUM_THREADS'] = '1'
    $startInfo.Environment['MKL_NUM_THREADS'] = '1'
    $startInfo.Environment['JULIA_PKG_PRECOMPILE_AUTO'] = '0'
    $startInfo.Environment['CUDA_VISIBLE_DEVICES'] = ''
    $startInfo.Environment['O5_CPU_EXACT_COMMAND'] = $command

    $process = [System.Diagnostics.Process]::new()
    $process.StartInfo = $startInfo
    $clock = [System.Diagnostics.Stopwatch]::StartNew()
    if (-not $process.Start()) { throw "Failed to start $caseId" }
    $pidValue = $process.Id
    $stdoutTask = $process.StandardOutput.ReadToEndAsync()
    $stderrTask = $process.StandardError.ReadToEndAsync()
    $launchBaselineRss = $null
    [int64]$sampledPeakRss = 0
    [int64]$sampleCount = 0
    [bool]$resourceStopped = $false
    while (-not $process.HasExited) {
        try {
            $process.Refresh()
            [int64]$rss = $process.WorkingSet64
            if ($null -eq $launchBaselineRss -and $rss -gt 0) { $launchBaselineRss = $rss }
            if ($rss -gt $sampledPeakRss) { $sampledPeakRss = $rss }
            $sampleCount += 1
            if ($rss -ge $rssStopBytes) {
                $resourceStopped = $true
                $process.Kill($true)
                break
            }
        } catch {
            # The process may exit between HasExited and Refresh.
        }
        Start-Sleep -Milliseconds 50
    }
    $process.WaitForExit()
    $clock.Stop()
    $stdout = $stdoutTask.GetAwaiter().GetResult()
    $stderr = $stderrTask.GetAwaiter().GetResult()
    $exitCode = $process.ExitCode
    try {
        $process.Refresh()
        [int64]$nativePeak = $process.PeakWorkingSet64
        if ($nativePeak -gt $sampledPeakRss) { $sampledPeakRss = $nativePeak }
    } catch {
        [int64]$nativePeak = 0
    }
    if ($null -eq $launchBaselineRss) { [int64]$launchBaselineRss = 0 }
    [int64]$incrementalPeak = [Math]::Max(
        [int64]0, [int64]($sampledPeakRss - [int64]$launchBaselineRss))

    if (-not (Test-Path -LiteralPath $caseRoot)) {
        [void](New-Item -ItemType Directory -Path $caseRoot)
    }
    [System.IO.File]::WriteAllText((Join-Path $caseRoot 'stdout.log'), $stdout,
        [System.Text.UTF8Encoding]::new($false))
    [System.IO.File]::WriteAllText((Join-Path $caseRoot 'stderr.log'), $stderr,
        [System.Text.UTF8Encoding]::new($false))
    $processReport = [ordered]@{
        command = $command
        pid = $pidValue
        exit_code = $exitCode
        cold_wall_seconds = $clock.Elapsed.TotalSeconds
        baseline_rss_bytes = [int64]$launchBaselineRss
        launch_first_sample_rss_bytes = [int64]$launchBaselineRss
        absolute_peak_rss_bytes = $sampledPeakRss
        incremental_peak_rss_bytes = $incrementalPeak
        native_peak_working_set_bytes = $nativePeak
        rss_sampling_interval_milliseconds = 50
        rss_sample_count = $sampleCount
        available_physical_bytes_at_start = $availableAtStart
        committed_bytes_at_start = $committedAtStart
        commit_limit_bytes = $commitLimit
        rss_stop_threshold_bytes = $rssStopBytes
        resource_stop_triggered = $resourceStopped
        baseline_stage = 'launch-first-positive-sample (failure fallback)'
        memory_method = 'Windows Process.WorkingSet64 at 50 ms plus PeakWorkingSet64; successful runs replace baseline with worker Sys.maxrss after imports/source loading and full GC immediately before build'
    }
    Write-JsonFile (Join-Path $caseRoot 'process.json') $processReport
    if ($exitCode -ne 0) {
        throw "Case $caseId failed with exit code $exitCode (resource_stop=$resourceStopped); see $caseRoot"
    }
    $workerPath = Join-Path $caseRoot 'worker.json'
    if (-not (Test-Path -LiteralPath $workerPath -PathType Leaf)) {
        throw "Case $caseId exited successfully but did not write worker.json"
    }
    $worker = Get-Content -Raw -LiteralPath $workerPath | ConvertFrom-Json
    [int64]$computeBaselineRss = $worker.process.prebuild_sys_maxrss_bytes
    $processReport.baseline_rss_bytes = $computeBaselineRss
    $processReport.incremental_peak_rss_bytes = [int64][Math]::Max(
        [int64]0, [int64]($sampledPeakRss - $computeBaselineRss))
    $processReport.baseline_stage = 'post-import/post-source-load/full-GC, immediately before build'
    Write-JsonFile (Join-Path $caseRoot 'process.json') $processReport
    $combined = [ordered]@{ worker = $worker; process = $processReport }
    Write-JsonFile (Join-Path $caseRoot 'result.json') $combined
    return [pscustomobject]@{ Id = $caseId; Worker = $worker; Process = $processReport }
}

$results = [System.Collections.Generic.List[object]]::new()
foreach ($case in $cases) {
    Write-Host ("Starting fresh process: method={0} N={1} repeat={2}" -f $case.Method, $case.N, $case.Repeat)
    $results.Add((Invoke-ColdCase $case))
}

$comparisons = [System.Collections.Generic.List[object]]::new()
foreach ($repeat in (($results | ForEach-Object { [int]$_.Worker.repeat }) | Sort-Object -Unique)) {
    foreach ($N in (($results | Where-Object { [int]$_.Worker.repeat -eq $repeat } |
        ForEach-Object { [int]$_.Worker.N }) | Sort-Object -Unique)) {
        $old = $results | Where-Object { $_.Worker.method -eq 'old' -and [int]$_.Worker.N -eq $N -and [int]$_.Worker.repeat -eq $repeat }
        $new = $results | Where-Object { $_.Worker.method -eq 'new' -and [int]$_.Worker.N -eq $N -and [int]$_.Worker.repeat -eq $repeat }
        if ($null -eq $old -or $null -eq $new) { continue }
        $oldEnergies = @($old.Worker.published_energies)
        $newEnergies = @($new.Worker.published_energies)
        $count = [Math]::Min($oldEnergies.Count, $newEnergies.Count)
        [double]$maximumError = 0.0
        for ($i = 0; $i -lt $count; $i++) {
            $maximumError = [Math]::Max($maximumError,
                [Math]::Abs([double]$oldEnergies[$i] - [double]$newEnergies[$i]))
        }
        $comparisons.Add([ordered]@{
            N = $N
            repeat = $repeat
            compared_published_states = $count
            maximum_absolute_energy_error = $maximumError
            old_dimension = [int]$old.Worker.dimension
            new_dimension = [int]$new.Worker.dimension
            old_cold_wall_seconds = [double]$old.Process.cold_wall_seconds
            new_cold_wall_seconds = [double]$new.Process.cold_wall_seconds
            solve_speedup_old_over_new = [double]$old.Worker.phase_seconds.solve /
                [double]$new.Worker.phase_seconds.solve
            total_speedup_old_over_new = [double]$old.Worker.phase_seconds.total /
                [double]$new.Worker.phase_seconds.total
            cold_wall_speedup_old_over_new = [double]$old.Process.cold_wall_seconds /
                [double]$new.Process.cold_wall_seconds
        })
    }
}

$aggregates = [System.Collections.Generic.List[object]]::new()
foreach ($N in (($results | ForEach-Object { [int]$_.Worker.N }) | Sort-Object -Unique)) {
    $oldRows = @($results | Where-Object {
        $_.Worker.method -eq 'old' -and [int]$_.Worker.N -eq $N })
    $newRows = @($results | Where-Object {
        $_.Worker.method -eq 'new' -and [int]$_.Worker.N -eq $N })
    if ($oldRows.Count -eq 0 -or $newRows.Count -eq 0) { continue }
    $oldMedian = [ordered]@{
        build_seconds = Get-Median @($oldRows | ForEach-Object { [double]$_.Worker.phase_seconds.build })
        solve_seconds = Get-Median @($oldRows | ForEach-Object { [double]$_.Worker.phase_seconds.solve })
        post_seconds = Get-Median @($oldRows | ForEach-Object { [double]$_.Worker.phase_seconds.post })
        total_seconds = Get-Median @($oldRows | ForEach-Object { [double]$_.Worker.phase_seconds.total })
        cold_wall_seconds = Get-Median @($oldRows | ForEach-Object { [double]$_.Process.cold_wall_seconds })
        absolute_peak_rss_bytes = Get-Median @($oldRows | ForEach-Object { [double]$_.Process.absolute_peak_rss_bytes })
        incremental_peak_rss_bytes = Get-Median @($oldRows | ForEach-Object { [double]$_.Process.incremental_peak_rss_bytes })
    }
    $newMedian = [ordered]@{
        build_seconds = Get-Median @($newRows | ForEach-Object { [double]$_.Worker.phase_seconds.build })
        solve_seconds = Get-Median @($newRows | ForEach-Object { [double]$_.Worker.phase_seconds.solve })
        post_seconds = Get-Median @($newRows | ForEach-Object { [double]$_.Worker.phase_seconds.post })
        total_seconds = Get-Median @($newRows | ForEach-Object { [double]$_.Worker.phase_seconds.total })
        cold_wall_seconds = Get-Median @($newRows | ForEach-Object { [double]$_.Process.cold_wall_seconds })
        absolute_peak_rss_bytes = Get-Median @($newRows | ForEach-Object { [double]$_.Process.absolute_peak_rss_bytes })
        incremental_peak_rss_bytes = Get-Median @($newRows | ForEach-Object { [double]$_.Process.incremental_peak_rss_bytes })
    }
    $energyErrors = @($comparisons | Where-Object { [int]$_.N -eq $N } |
        ForEach-Object { [double]$_.maximum_absolute_energy_error })
    $aggregates.Add([ordered]@{
        N = $N
        repeats_per_method = [Math]::Min($oldRows.Count, $newRows.Count)
        old_median = $oldMedian
        new_median = $newMedian
        old_over_new = [ordered]@{
            build_speedup = [double]$oldMedian.build_seconds / [double]$newMedian.build_seconds
            solve_speedup = [double]$oldMedian.solve_seconds / [double]$newMedian.solve_seconds
            post_speedup = [double]$oldMedian.post_seconds / [double]$newMedian.post_seconds
            total_speedup = [double]$oldMedian.total_seconds / [double]$newMedian.total_seconds
            cold_wall_speedup = [double]$oldMedian.cold_wall_seconds / [double]$newMedian.cold_wall_seconds
            absolute_peak_rss_reduction_factor = [double]$oldMedian.absolute_peak_rss_bytes /
                [double]$newMedian.absolute_peak_rss_bytes
            incremental_peak_rss_reduction_factor = [double]$oldMedian.incremental_peak_rss_bytes /
                [double]$newMedian.incremental_peak_rss_bytes
        }
        maximum_absolute_energy_error_across_repeats =
            if ($energyErrors.Count -eq 0) { $null } else { ($energyErrors | Measure-Object -Maximum).Maximum }
    })
}

$summary = [ordered]@{
    schema_version = 'o5-cpu-n9-comparison-run-v1'
    mode = 'n9-local-cpu'
    run_id = $runId
    run_root = $runRoot
    expected_processes = $Methods.Count * $Repeats.Count
    completed_processes = $results.Count
    fixed_contract = [ordered]@{
        Ns = @(9)
        methods = @($Methods)
        repeats = @($Repeats)
        sector = '00p'
        target_ell = 0
        solve_states = 16
        published_states = 8
        ncv = 80
        eig_tol = 1.0e-8
        precision = 'Float64'
        julia_threads = 1
    }
    cases = @($results | ForEach-Object {
        [ordered]@{
            id = $_.Id
            method = $_.Worker.method
            N = $_.Worker.N
            repeat = $_.Worker.repeat
            build_seconds = $_.Worker.phase_seconds.build
            solve_seconds = $_.Worker.phase_seconds.solve
            post_seconds = $_.Worker.phase_seconds.post
            total_seconds = $_.Worker.phase_seconds.total
            cold_wall_seconds = $_.Process.cold_wall_seconds
            absolute_peak_rss_bytes = $_.Process.absolute_peak_rss_bytes
            incremental_peak_rss_bytes = $_.Process.incremental_peak_rss_bytes
            maximum_solver_residual = $_.Worker.maximum_residuals.solver_returned
        }
    })
    comparisons = @($comparisons)
    aggregates = @($aggregates)
}
Write-JsonFile (Join-Path $runRoot 'summary.json') $summary

$csv = [System.Collections.Generic.List[string]]::new()
$csv.Add('case_id,method,N,repeat,build_seconds,solve_seconds,post_seconds,total_seconds,cold_wall_seconds,absolute_peak_rss_bytes,incremental_peak_rss_bytes,maximum_solver_residual')
foreach ($result in $results) {
    $csv.Add(('{0},{1},{2},{3},{4},{5},{6},{7},{8},{9},{10},{11}' -f
        $result.Id, $result.Worker.method, $result.Worker.N, $result.Worker.repeat,
        $result.Worker.phase_seconds.build, $result.Worker.phase_seconds.solve,
        $result.Worker.phase_seconds.post, $result.Worker.phase_seconds.total,
        $result.Process.cold_wall_seconds, $result.Process.absolute_peak_rss_bytes,
        $result.Process.incremental_peak_rss_bytes,
        $result.Worker.maximum_residuals.solver_returned))
}
[System.IO.File]::WriteAllLines((Join-Path $runRoot 'summary.csv'), $csv,
    [System.Text.UTF8Encoding]::new($false))
Write-Host "Completed $($results.Count) fresh Julia processes: $runRoot"
