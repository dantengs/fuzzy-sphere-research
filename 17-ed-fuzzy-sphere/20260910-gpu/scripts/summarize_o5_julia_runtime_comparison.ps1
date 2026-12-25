[CmdletBinding()]
param(
    [Parameter(Mandatory=$true)][string]$RunRoot
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$runRootPath = [IO.Path]::GetFullPath($RunRoot)
if (-not (Test-Path -LiteralPath $runRootPath)) {
    throw "Run root not found: $runRootPath"
}

function Get-Median {
    param([object[]]$Values)
    $numbers = @($Values | Where-Object { $null -ne $_ } | ForEach-Object { [double]$_ } | Sort-Object)
    if (-not $numbers.Count) { return $null }
    $middle = [math]::Floor($numbers.Count / 2)
    if (($numbers.Count % 2) -eq 1) { return $numbers[$middle] }
    return ($numbers[$middle - 1] + $numbers[$middle]) / 2.0
}

$rows = [Collections.Generic.List[object]]::new()
$spectra = @{}
foreach ($directory in @(Get-ChildItem -Directory -LiteralPath $runRootPath | Sort-Object Name)) {
    $summaryPath = Join-Path $directory.FullName 'summary.json'
    $runtimePath = Join-Path $directory.FullName 'runtime.json'
    $telemetryPath = Join-Path $directory.FullName 'external_telemetry.json'
    $spectrumPath = Join-Path $directory.FullName 'spectrum.csv'
    if (-not ((Test-Path -LiteralPath $summaryPath) -and
              (Test-Path -LiteralPath $runtimePath) -and
              (Test-Path -LiteralPath $telemetryPath) -and
              (Test-Path -LiteralPath $spectrumPath))) {
        continue
    }
    $summary = Get-Content -Raw -LiteralPath $summaryPath | ConvertFrom-Json
    $runtime = Get-Content -Raw -LiteralPath $runtimePath | ConvertFrom-Json
    $telemetry = Get-Content -Raw -LiteralPath $telemetryPath | ConvertFrom-Json
    $phase = $summary.phase_seconds
    $build = [double]$phase.basis + [double]$phase.coefficient + [double]$phase.operator
    $transferPost = [double]$phase.h2d + [double]$phase.d2h + [double]$phase.post_validation
    $key = "N$($summary.N)-$($runtime.actual_julia_version)"
    if (-not $spectra.ContainsKey($key)) { $spectra[$key] = @() }
    $energies = @((Import-Csv -LiteralPath $spectrumPath) | ForEach-Object { [double]$_.energy })
    $spectra[$key] += ,$energies
    $rows.Add([pscustomobject][ordered]@{
        run = $directory.Name
        N = [int]$summary.N
        julia_version = [string]$runtime.actual_julia_version
        dimension = [int]$summary.dimension
        nnz = [int]$summary.nnz
        build_seconds = $build
        gpu_eigensolve_seconds = [double]$phase.gpu_eigensolve
        transfer_and_post_seconds = $transferPost
        total_compute_seconds = [double]$summary.total_compute_seconds
        process_wall_seconds = [double]$runtime.process_wall_seconds
        cuda_used_high_bytes = [double]$summary.cuda_pool_high_water.used_high_bytes
        cuda_reserved_high_bytes = [double]$summary.cuda_pool_high_water.reserved_high_bytes
        external_gpu_increment_mib = $telemetry.peak_gpu_increment_over_baseline_mib
        peak_cpu_working_set_bytes = $telemetry.peak_cpu_working_set_bytes
        max_residual = [double]$summary.validation.max_residual
        matvec_relative_error = [double]$summary.validation.gpu_cpu_matvec_relative_error
        orthogonality_defect = [double]$summary.validation.orthogonality_defect
        gpu_cpu_spectrum_max_error = $summary.validation.gpu_cpu_spectrum_max_error
        n6_old_spectrum_max_error = $summary.validation.n6_old_spectrum_max_error
        converged = [int]$summary.solver.converged
        numops = [int]$summary.solver.numops
        baseline_gpu_used_mib = $telemetry.baseline.gpu_used_mib
        baseline_gpu_utilization_percent = $telemetry.baseline.gpu_utilization_percent
    })
}

if (-not $rows.Count) { throw "No complete benchmark runs found under $runRootPath" }
$rows | Export-Csv -NoTypeInformation -LiteralPath (Join-Path $runRootPath 'runs.csv') -Encoding utf8

$medians = [Collections.Generic.List[object]]::new()
foreach ($n in 6,7,8) {
    foreach ($version in '1.10.12','1.11.7') {
        $items = @($rows | Where-Object { ($_.N -eq $n) -and ($_.julia_version -eq $version) })
        if (-not $items.Count) { continue }
        $medians.Add([pscustomobject][ordered]@{
            N = $n
            julia_version = $version
            repeats = $items.Count
            dimension = $items[0].dimension
            nnz = $items[0].nnz
            build_seconds = Get-Median @($items.build_seconds)
            gpu_eigensolve_seconds = Get-Median @($items.gpu_eigensolve_seconds)
            transfer_and_post_seconds = Get-Median @($items.transfer_and_post_seconds)
            total_compute_seconds = Get-Median @($items.total_compute_seconds)
            process_wall_seconds = Get-Median @($items.process_wall_seconds)
            cuda_used_high_bytes = Get-Median @($items.cuda_used_high_bytes)
            cuda_reserved_high_bytes = Get-Median @($items.cuda_reserved_high_bytes)
            external_gpu_increment_mib = Get-Median @($items.external_gpu_increment_mib)
            peak_cpu_working_set_bytes = Get-Median @($items.peak_cpu_working_set_bytes)
            maximum_residual = ($items.max_residual | Measure-Object -Maximum).Maximum
            maximum_matvec_relative_error = ($items.matvec_relative_error | Measure-Object -Maximum).Maximum
            maximum_orthogonality_defect = ($items.orthogonality_defect | Measure-Object -Maximum).Maximum
            minimum_converged = ($items.converged | Measure-Object -Minimum).Minimum
        })
    }
}

$comparisons = [Collections.Generic.List[object]]::new()
foreach ($n in 6,7,8) {
    $old = $medians | Where-Object { ($_.N -eq $n) -and ($_.julia_version -eq '1.10.12') }
    $new = $medians | Where-Object { ($_.N -eq $n) -and ($_.julia_version -eq '1.11.7') }
    if (($null -eq $old) -or ($null -eq $new)) { continue }
    $spectrumError = 0.0
    $oldSpectra = @($spectra["N$n-1.10.12"])
    $newSpectra = @($spectra["N$n-1.11.7"])
    foreach ($left in $oldSpectra) {
        foreach ($right in $newSpectra) {
            for ($i = 0; $i -lt [math]::Min($left.Count, $right.Count); $i++) {
                $spectrumError = [math]::Max($spectrumError, [math]::Abs($left[$i] - $right[$i]))
            }
        }
    }
    $comparisons.Add([pscustomobject][ordered]@{
        N = $n
        build_speedup_110_over_111 = $old.build_seconds / $new.build_seconds
        eigensolve_speedup_110_over_111 = $old.gpu_eigensolve_seconds / $new.gpu_eigensolve_seconds
        total_compute_speedup_110_over_111 = $old.total_compute_seconds / $new.total_compute_seconds
        process_wall_speedup_110_over_111 = $old.process_wall_seconds / $new.process_wall_seconds
        cuda_used_high_ratio_110_over_111 = $old.cuda_used_high_bytes / $new.cuda_used_high_bytes
        cuda_reserved_high_ratio_110_over_111 = $old.cuda_reserved_high_bytes / $new.cuda_reserved_high_bytes
        peak_cpu_working_set_ratio_110_over_111 = $old.peak_cpu_working_set_bytes / $new.peak_cpu_working_set_bytes
        cross_runtime_spectrum_max_error = $spectrumError
    })
}

$warmProfiles = [Collections.Generic.List[object]]::new()
$warmProfileSpectrumError = 0.0
$warmProfileSpectra = [Collections.Generic.List[object]]::new()
foreach ($directory in @(Get-ChildItem -Directory -LiteralPath $runRootPath | Where-Object { $_.Name -like 'warm-profile2-*' } | Sort-Object Name)) {
    foreach ($pass in 1,2) {
        $summaryPath = Join-Path $directory.FullName "pass$pass\summary.json"
        $spectrumPath = Join-Path $directory.FullName "pass$pass\spectrum.csv"
        if (-not ((Test-Path -LiteralPath $summaryPath) -and (Test-Path -LiteralPath $spectrumPath))) { continue }
        $summary = Get-Content -Raw -LiteralPath $summaryPath | ConvertFrom-Json
        $phase = $summary.phase_seconds
        $warmProfiles.Add([pscustomobject][ordered]@{
            julia_version = [string]$summary.runtime.julia_version
            pass = $pass
            N = [int]$summary.N
            build_seconds = [double]$phase.basis + [double]$phase.coefficient + [double]$phase.operator
            gpu_eigensolve_seconds = [double]$phase.gpu_eigensolve
            total_compute_seconds = [double]$summary.total_compute_seconds
            cuda_used_high_bytes = [double]$summary.cuda_pool_high_water.used_high_bytes
            cuda_reserved_high_bytes = [double]$summary.cuda_pool_high_water.reserved_high_bytes
            numops = [int]$summary.solver.numops
            max_residual = [double]$summary.validation.max_residual
        })
        $warmProfileSpectra.Add(@((Import-Csv -LiteralPath $spectrumPath) | ForEach-Object { [double]$_.energy }))
    }
}
for ($leftIndex = 0; $leftIndex -lt $warmProfileSpectra.Count; $leftIndex++) {
    for ($rightIndex = $leftIndex + 1; $rightIndex -lt $warmProfileSpectra.Count; $rightIndex++) {
        $left = $warmProfileSpectra[$leftIndex]
        $right = $warmProfileSpectra[$rightIndex]
        for ($i = 0; $i -lt [math]::Min($left.Count, $right.Count); $i++) {
            $warmProfileSpectrumError = [math]::Max($warmProfileSpectrumError, [math]::Abs($left[$i] - $right[$i]))
        }
    }
}
$warmComparison = $null
if ($warmProfiles.Count -eq 4) {
    $oldCold = $warmProfiles | Where-Object { ($_.julia_version -eq '1.10.12') -and ($_.pass -eq 1) }
    $oldWarm = $warmProfiles | Where-Object { ($_.julia_version -eq '1.10.12') -and ($_.pass -eq 2) }
    $newCold = $warmProfiles | Where-Object { ($_.julia_version -eq '1.11.7') -and ($_.pass -eq 1) }
    $newWarm = $warmProfiles | Where-Object { ($_.julia_version -eq '1.11.7') -and ($_.pass -eq 2) }
    $warmComparison = [pscustomobject][ordered]@{
        N = $oldCold.N
        julia110_first_call_eigensolve_overhead_seconds = $oldCold.gpu_eigensolve_seconds - $oldWarm.gpu_eigensolve_seconds
        julia111_first_call_eigensolve_overhead_seconds = $newCold.gpu_eigensolve_seconds - $newWarm.gpu_eigensolve_seconds
        julia111_extra_first_call_overhead_seconds = ($newCold.gpu_eigensolve_seconds - $newWarm.gpu_eigensolve_seconds) - ($oldCold.gpu_eigensolve_seconds - $oldWarm.gpu_eigensolve_seconds)
        steady_eigensolve_speedup_110_over_111 = $oldWarm.gpu_eigensolve_seconds / $newWarm.gpu_eigensolve_seconds
        steady_total_compute_speedup_110_over_111 = $oldWarm.total_compute_seconds / $newWarm.total_compute_seconds
        maximum_cross_pass_spectrum_error = $warmProfileSpectrumError
    }
}

$firstSummary = Get-Content -Raw -LiteralPath (Join-Path (Get-ChildItem -Directory -LiteralPath $runRootPath | Sort-Object Name | Select-Object -First 1).FullName 'summary.json') | ConvertFrom-Json
$result = [pscustomobject][ordered]@{
    schema_version = 'o5-julia110-vs-julia111-systematic-v1'
    generated_utc = (Get-Date).ToUniversalTime().ToString('o')
    run_root = $runRootPath
    protocol = [pscustomobject][ordered]@{
        Ns = @(6,7,8)
        solver = 'KrylovKit.Arnoldi'
        precision = 'Float64'
        solve_states = 16
        reported_states = 8
        ncv = 80
        eig_tol = 1e-8
        julia_threads = 1
        blas_threads = 1
        gpu = $firstSummary.runtime.gpu_name
        cuda_jl = $firstSummary.runtime.cuda_jl_version
        cuda_runtime = $firstSummary.runtime.cuda_runtime_version
        full_mscheme_constructed = $false
        native_exact_l_basis = $true
    }
    medians = $medians
    comparisons = $comparisons
    warm_profiles = $warmProfiles
    warm_comparison = $warmComparison
}
$result | ConvertTo-Json -Depth 7 | Set-Content -LiteralPath (Join-Path $runRootPath 'systematic_summary.json') -Encoding utf8
$comparisons | Format-Table -AutoSize
