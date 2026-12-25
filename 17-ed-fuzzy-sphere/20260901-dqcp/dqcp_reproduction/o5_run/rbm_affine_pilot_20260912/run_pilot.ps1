param(
    [string]$OutDir = ""
)

$ErrorActionPreference = "Stop"
$pilotDir = $PSScriptRoot
$projectDir = (Resolve-Path -LiteralPath (Join-Path $pilotDir "..\..")).Path
$workspaceDir = (Resolve-Path -LiteralPath (Join-Path $projectDir "..")).Path
$juliaExe = Join-Path $workspaceDir ".runtime\julia-1.10.12\bin\julia.exe"
$juliaDepot = Join-Path $workspaceDir ".julia-depot"
$pilotScript = Join-Path $pilotDir "o5_affine_rbm_pilot.jl"
$productionSource = Join-Path $projectDir "o5_run\o5_vector_scan.jl"
$projectToml = Join-Path $projectDir "Project.toml"
$manifestToml = Join-Path $projectDir "Manifest.toml"

if (-not (Test-Path -LiteralPath $juliaExe -PathType Leaf)) {
    throw "Locked Julia runtime not found: $juliaExe"
}
if (-not (Test-Path -LiteralPath $juliaDepot -PathType Container)) {
    throw "Locked Julia depot not found: $juliaDepot"
}
if ([string]::IsNullOrWhiteSpace($OutDir)) {
    $stamp = Get-Date -Format "yyyyMMddTHHmmss"
    $OutDir = Join-Path $pilotDir "runs\$stamp"
}
$OutDir = [System.IO.Path]::GetFullPath($OutDir)
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null

function Invoke-PilotMode {
    param(
        [Parameter(Mandatory=$true)][string]$Mode
    )
    $stdoutPath = Join-Path $OutDir "${Mode}_stdout.log"
    $stderrPath = Join-Path $OutDir "${Mode}_stderr.log"
    $psi = [System.Diagnostics.ProcessStartInfo]::new()
    $psi.FileName = $juliaExe
    $psi.WorkingDirectory = $projectDir
    $psi.UseShellExecute = $false
    $psi.CreateNoWindow = $true
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError = $true
    foreach ($argument in @(
        "--startup-file=no",
        "--compiled-modules=no",
        "--threads=1",
        "--project=$projectDir",
        $pilotScript,
        "--mode=$Mode",
        "--outdir=$OutDir"
    )) {
        [void]$psi.ArgumentList.Add($argument)
    }
    $psi.Environment["JULIA_DEPOT_PATH"] = $juliaDepot
    $psi.Environment["JULIA_NUM_THREADS"] = "1"
    $psi.Environment["OPENBLAS_NUM_THREADS"] = "1"
    $psi.Environment["JULIA_PKG_PRECOMPILE_AUTO"] = "0"

    $process = [System.Diagnostics.Process]::new()
    $process.StartInfo = $psi
    $timer = [System.Diagnostics.Stopwatch]::StartNew()
    [void]$process.Start()
    $stdoutTask = $process.StandardOutput.ReadToEndAsync()
    $stderrTask = $process.StandardError.ReadToEndAsync()
    [long]$peakRss = 0
    while (-not $process.WaitForExit(50)) {
        try {
            $process.Refresh()
            if ($process.WorkingSet64 -gt $peakRss) {
                $peakRss = $process.WorkingSet64
            }
        } catch {
            # The process may exit between WaitForExit and Refresh.
        }
    }
    $process.WaitForExit()
    $timer.Stop()
    $stdout = $stdoutTask.GetAwaiter().GetResult()
    $stderr = $stderrTask.GetAwaiter().GetResult()
    Set-Content -LiteralPath $stdoutPath -Value $stdout -Encoding utf8
    Set-Content -LiteralPath $stderrPath -Value $stderr -Encoding utf8
    if ($process.ExitCode -ne 0) {
        throw "Julia $Mode mode failed with exit code $($process.ExitCode); see $stderrPath"
    }
    return [pscustomobject]@{
        mode = $Mode
        wall_seconds = $timer.Elapsed.TotalSeconds
        peak_rss_bytes = $peakRss
        peak_rss_mib = $peakRss / 1MB
        stdout_path = $stdoutPath
        stderr_path = $stderrPath
    }
}

$directProcess = Invoke-PilotMode -Mode "direct"
$rbProcess = Invoke-PilotMode -Mode "rb"
$direct = Import-Csv -LiteralPath (Join-Path $OutDir "direct_internal_summary.csv")
$rb = Import-Csv -LiteralPath (Join-Path $OutDir "rb_internal_summary.csv")
$directGrid = @(Import-Csv -LiteralPath (Join-Path $OutDir "direct_grid.csv"))
$rbGrid = @(Import-Csv -LiteralPath (Join-Path $OutDir "rb_grid.csv"))
if ($directGrid.Count -ne $rbGrid.Count) {
    throw "Direct and RB grids have different row counts"
}
$maxFullGridEnergyError = 0.0
for ($index = 0; $index -lt $directGrid.Count; $index++) {
    if ($directGrid[$index].u1 -ne $rbGrid[$index].u1 -or $directGrid[$index].h1 -ne $rbGrid[$index].h1) {
        throw "Direct and RB grid ordering mismatch at row $index"
    }
    $difference = [math]::Abs([double]$rbGrid[$index].ritz_energy - [double]$directGrid[$index].exact_energy)
    if ($difference -gt $maxFullGridEnergyError) {
        $maxFullGridEnergyError = $difference
    }
}

$coldSpeedup = $directProcess.wall_seconds / $rbProcess.wall_seconds
$internalSpeedup = [double]$direct.internal_seconds / [double]$rb.internal_seconds
$onlineGridSpeedup = [double]$direct.grid_seconds / [double]$rb.reduced_grid_seconds
$peakMemoryRatio = $rbProcess.peak_rss_bytes / [double]$directProcess.peak_rss_bytes
$coldGate = $coldSpeedup -ge 2.0
$memoryGate = $peakMemoryRatio -le 1.25

$gates = [ordered]@{
    raw_component_hermiticity = [ordered]@{
        status = if ([double]$rb.max_raw_hermiticity_relative_error -le 1.0e-12) { "pass" } else { "fail" }
        value = [double]$rb.max_raw_hermiticity_relative_error
        threshold = "max_raw_relative<=1e-12"
        note = "Measured on each raw affine component before explicit symmetrization."
    }
    affine_action = [ordered]@{
        status = if ([bool]::Parse($rb.affine_gate)) { "pass" } else { "fail" }
        value = [double]$rb.max_affine_action_relative_error
        threshold = "<=1e-12"
    }
    off_snapshot_holdouts = [ordered]@{
        status = if ([bool]::Parse($rb.holdout_count_gate)) { "pass" } else { "fail" }
        value = [int]$rb.holdout_count
        threshold = ">=10"
    }
    ritz_upper_bound = [ordered]@{
        status = if ([bool]::Parse($rb.upper_bound_gate)) { "pass" } else { "fail" }
        value = [double]$rb.min_ritz_minus_exact
        threshold = ">=-1e-10"
    }
    direct_vs_gram_residual = [ordered]@{
        status = if ([bool]::Parse($rb.residual_gate)) { "pass" } else { "fail" }
        value = [double]$rb.max_direct_vs_gram_residual_difference
        threshold = "abs<=1e-11 or rel<=1e-8"
    }
    analytic_slopes = [ordered]@{
        status = if ([bool]::Parse($rb.slope_gate)) { "pass" } else { "fail" }
        value = [math]::Max([double]$rb.max_rb_vs_exact_hf_slope_abs, [double]$rb.max_exact_hf_vs_fd_slope_abs)
        rb_vs_exact_hf_max_abs = [double]$rb.max_rb_vs_exact_hf_slope_abs
        exact_hf_vs_fd_max_abs = [double]$rb.max_exact_hf_vs_fd_slope_abs
        threshold = "rel<=1e-7 or abs<=1e-9"
    }
    rank = [ordered]@{
        status = if ([bool]::Parse($rb.rank_gate)) { "pass" } else { "fail" }
        value = [int]$rb.retained_rank
        retained = [int]$rb.retained_rank
        requested_grid_points = [int]$rb.requested_grid_points
        threshold = "rank<grid_points/2"
    }
    full_grid_energy = [ordered]@{
        status = if ($maxFullGridEnergyError -le 1.0e-10) { "pass" } else { "fail" }
        value = $maxFullGridEnergyError
        threshold = "max_abs<=1e-10"
        note = "Diagnostic comparison of all 441 independently generated direct and RB grid energies."
    }
    protected_dimensions = [ordered]@{
        status = "unmeasured"
        reason = "Pilot intentionally isolates the singlet-even ground-state sector; the production protected multiplets span other sectors."
        threshold = "<=5e-4"
    }
    tuning_cost = [ordered]@{
        status = "unmeasured"
        reason = "A ground-sector-only Ritz calculation cannot reproduce the production multi-sector CFT tuning cost."
        threshold = "<=5e-4"
    }
    cold_end_to_end_speedup = [ordered]@{
        status = if ($coldGate) { "pass" } else { "fail" }
        value = $coldSpeedup
        threshold = ">=2"
        method = "two fresh Julia 1.10.12 processes; runtime/package load, basis/operators, solves, validation, and file output included"
    }
    peak_memory = [ordered]@{
        status = if ($memoryGate) { "pass" } else { "fail" }
        ratio = $peakMemoryRatio
        threshold = "<=1.25"
        method = "50 ms polling of Windows process WorkingSet64"
    }
}

$physicsPass = @(
    $gates.raw_component_hermiticity.status,
    $gates.affine_action.status,
    $gates.off_snapshot_holdouts.status,
    $gates.ritz_upper_bound.status,
    $gates.direct_vs_gram_residual.status,
    $gates.analytic_slopes.status,
    $gates.rank.status,
    $gates.full_grid_energy.status
) -notcontains "fail"
$performancePass = $coldGate -and $memoryGate

function Get-Sha256 {
    param([Parameter(Mandatory=$true)][string]$Path)
    return (Get-FileHash -Algorithm SHA256 -LiteralPath $Path).Hash.ToLowerInvariant()
}

$cpuModel = $env:PROCESSOR_IDENTIFIER
try {
    $queriedCpu = Get-CimInstance -ClassName Win32_Processor | Select-Object -First 1 -ExpandProperty Name
    if (-not [string]::IsNullOrWhiteSpace($queriedCpu)) {
        $cpuModel = $queriedCpu.Trim()
    }
} catch {
    # PROCESSOR_IDENTIFIER remains an explicit fallback on restricted hosts.
}
$gitBranch = ((& git -C $workspaceDir branch --show-current) -join "").Trim()
$gitHeadCommit = ((& git -C $workspaceDir rev-parse HEAD) -join "").Trim()
$gitStatusText = ((& git -C $workspaceDir status --porcelain) -join "`n").Trim()
$provenance = [ordered]@{
    branch = $gitBranch
    git_head_commit = $gitHeadCommit
    worktree_dirty = -not [string]::IsNullOrWhiteSpace($gitStatusText)
    input_hashes_sha256 = [ordered]@{
        production_source = Get-Sha256 -Path $productionSource
        pilot_script = Get-Sha256 -Path $pilotScript
        run_harness = Get-Sha256 -Path $PSCommandPath
        project_toml = Get-Sha256 -Path $projectToml
        manifest_toml = Get-Sha256 -Path $manifestToml
    }
    input_paths = [ordered]@{
        production_source = "dqcp_reproduction/o5_run/o5_vector_scan.jl"
        pilot_script = "dqcp_reproduction/o5_run/rbm_affine_pilot_20260912/o5_affine_rbm_pilot.jl"
        run_harness = "dqcp_reproduction/o5_run/rbm_affine_pilot_20260912/run_pilot.ps1"
        project_toml = "dqcp_reproduction/Project.toml"
        manifest_toml = "dqcp_reproduction/Manifest.toml"
    }
    runtime = [ordered]@{
        julia_version = $rb.julia_version
        fuzzified_version = $rb.fuzzified_version
        julia_executable = $juliaExe
        julia_depot = $juliaDepot
        startup_file = "no"
        compiled_modules = "no"
    }
    compute = [ordered]@{
        cpu_model = $cpuModel
        cpu_architecture = [System.Runtime.InteropServices.RuntimeInformation]::OSArchitecture.ToString()
        logical_processors_visible = [System.Environment]::ProcessorCount
        blas_vendor = $rb.blas_vendor
        blas_config = $rb.blas_config
        julia_threads_actual = [int]$rb.julia_threads
        blas_threads_actual = [int]$rb.blas_threads
        fuzzified_threads_actual = [int]$rb.fuzzified_threads
        julia_num_threads_environment = "1"
        openblas_num_threads_environment = "1"
    }
}

$summary = [ordered]@{
    project_state_version = "arxiv2609-impact-v1"
    benchmark = "ordinary O(5) affine reduced basis / eigenvector continuation"
    validation_scope = "conditional_ground_sector_validation"
    created_utc = (Get-Date).ToUniversalTime().ToString("o")
    scope = [ordered]@{
        nm = [int]$rb.nm
        basis_dimension = [int]$rb.basis_dimension
        sector = "highest-weight (q1,q2,parity)=(0,0,0), Ry=+1"
        hamiltonian = "H_density - U1*H_gradient + h1*H_field"
        u_range = @(0.237, 0.257, 21)
        h_range = @(-0.126, -0.106, 21)
        requested_grid_points = [int]$rb.requested_grid_points
        snapshot_count = [int]$rb.snapshot_count
        retained_rank = [int]$rb.retained_rank
        holdout_count = [int]$rb.holdout_count
        limitation = "Dense single symmetry block; not a production multi-sector iterative-solver proxy."
    }
    numerical = [ordered]@{
        retained_snapshot_condition = [double]$rb.retained_snapshot_condition
        raw_snapshot_condition = [double]$rb.raw_snapshot_condition
        reduced_basis_orthogonality_error = [double]$rb.reduced_basis_orthogonality_error
        max_ritz_minus_exact = [double]$rb.max_ritz_minus_exact
        min_ritz_minus_exact = [double]$rb.min_ritz_minus_exact
        max_ritz_direct_residual = [double]$rb.max_ritz_direct_residual
        max_full_grid_energy_abs_error = $maxFullGridEnergyError
        max_component_subspace_invariance_relative_error = [double]$rb.max_component_subspace_invariance_relative_error
        raw_component_hermiticity = [ordered]@{
            a0_absolute = [double]$rb.a0_raw_hermiticity_absolute_error
            au_absolute = [double]$rb.au_raw_hermiticity_absolute_error
            ah_absolute = [double]$rb.ah_raw_hermiticity_absolute_error
            max_absolute = [double]$rb.max_raw_hermiticity_absolute_error
            a0_relative = [double]$rb.a0_raw_hermiticity_relative_error
            au_relative = [double]$rb.au_raw_hermiticity_relative_error
            ah_relative = [double]$rb.ah_raw_hermiticity_relative_error
            max_relative = [double]$rb.max_raw_hermiticity_relative_error
            measurement_stage = "before explicit symmetrization"
        }
    }
    timing = [ordered]@{
        direct_cold_wall_seconds = $directProcess.wall_seconds
        rb_cold_wall_seconds = $rbProcess.wall_seconds
        cold_speedup = $coldSpeedup
        direct_internal_seconds = [double]$direct.internal_seconds
        rb_internal_seconds = [double]$rb.internal_seconds
        internal_speedup = $internalSpeedup
        direct_online_grid_seconds = [double]$direct.grid_seconds
        rb_online_grid_seconds = [double]$rb.reduced_grid_seconds
        online_grid_only_speedup = $onlineGridSpeedup
        online_grid_only_definition = "Matched 441-point grid loops only; excludes process startup, workspace/operator setup, snapshots, projection, validation, and output aggregation."
    }
    memory = [ordered]@{
        direct_peak_rss_mib = $directProcess.peak_rss_mib
        rb_peak_rss_mib = $rbProcess.peak_rss_mib
        rb_over_direct_ratio = $peakMemoryRatio
    }
    gates = $gates
    provenance = $provenance
    conditional_validation_pass = $physicsPass
    physics_validation_pass = $physicsPass
    performance_validation_pass = $performancePass
    overall_result = if ($physicsPass -and $performancePass) { "conditional_ground_sector_validation_performance_pass" } elseif ($physicsPass) { "conditional_ground_sector_validation_performance_fail" } else { "conditional_ground_sector_validation_failed" }
}

$jsonPath = Join-Path $OutDir "benchmark_summary.json"
$summary | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $jsonPath -Encoding utf8
$provenance | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath (Join-Path $OutDir "provenance_receipt.json") -Encoding utf8

$gateRows = foreach ($entry in $gates.GetEnumerator()) {
    [pscustomobject]@{
        gate = $entry.Key
        status = $entry.Value.status
        value = if ($entry.Value.Contains("value")) { $entry.Value.value } elseif ($entry.Value.Contains("ratio")) { $entry.Value.ratio } else { "" }
        threshold = $entry.Value.threshold
    }
}
$gateRows | Export-Csv -LiteralPath (Join-Path $OutDir "gate_summary.csv") -NoTypeInformation -Encoding utf8

$report = @(
    "# Ordinary O(5) affine reduced-basis pilot",
    "",
    "Result: **$($summary.overall_result)**. Conditional ground-sector validation: **$physicsPass**; complete cold-performance validation: **$performancePass**.",
    "",
    "This is a real N_orb=4 calculation in the production six-flavour O(5) singlet-even sector (basis dimension $($rb.basis_dimension)), not a toy matrix. It is a dense one-block pilot and is not a production multi-sector iterative-solver proxy. The tested grid has $($rb.requested_grid_points) points, $($rb.snapshot_count) exact snapshots, retained rank $($rb.retained_rank), and $($rb.holdout_count) off-snapshot exact holdouts.",
    "",
    "## Accuracy",
    "",
    "- Maximum raw-component Hermiticity relative error before symmetrization: $($rb.max_raw_hermiticity_relative_error) (component absolute values: A0=$($rb.a0_raw_hermiticity_absolute_error), AU=$($rb.au_raw_hermiticity_absolute_error), Ah=$($rb.ah_raw_hermiticity_absolute_error)).",
    "- Maximum affine-action relative mismatch: $($rb.max_affine_action_relative_error).",
    "- Ritz-minus-exact energy range on holdouts: [$($rb.min_ritz_minus_exact), $($rb.max_ritz_minus_exact)].",
    "- Maximum direct Ritz residual: $($rb.max_ritz_direct_residual).",
    "- Maximum direct-vs-256-bit-offline-Gram residual difference: $($rb.max_direct_vs_gram_residual_difference).",
    "- Maximum independent direct-vs-RB energy difference over all 441 grid points: $maxFullGridEnergyError.",
    "- Maximum leakage of the retained subspace under an individual affine component: $($rb.max_component_subspace_invariance_relative_error).",
    "- Maximum RB-analytic vs exact Hellmann-Feynman slope absolute error: $($rb.max_rb_vs_exact_hf_slope_abs).",
    "- Maximum exact Hellmann-Feynman vs stable finite-difference slope absolute error: $($rb.max_exact_hf_vs_fd_slope_abs).",
    "",
    "## Performance",
    "",
    "- Cold direct wall: $([math]::Round($directProcess.wall_seconds, 6)) s; cold complete RB wall: $([math]::Round($rbProcess.wall_seconds, 6)) s; speedup: $([math]::Round($coldSpeedup, 4))x.",
    "- Online-grid-only direct/RB loops: $($direct.grid_seconds) / $($rb.reduced_grid_seconds) s; online-only speedup: $([math]::Round($onlineGridSpeedup, 4))x.",
    "- Direct internal workflow: $($direct.internal_seconds) s; RB internal workflow: $($rb.internal_seconds) s; speedup: $([math]::Round($internalSpeedup, 4))x.",
    "- Peak RSS direct/RB: $([math]::Round($directProcess.peak_rss_mib, 2)) / $([math]::Round($rbProcess.peak_rss_mib, 2)) MiB; ratio $([math]::Round($peakMemoryRatio, 4)).",
    "",
    "The online-only speedup is not an end-to-end claim: it excludes process startup, setup, snapshots, projection, validation, and output aggregation. The cold comparison uses two fresh one-thread Julia processes and includes runtime/package load, workspace and operator construction, all solves, RB snapshot/projection work, exact holdout/slope validation, and output. Protected dimensions and the production tuning cost are unmeasured because they require multiplets from sectors deliberately excluded from this shortest ground-sector pilot.",
    "",
    "Exact branch, source/project/script hashes, Julia/FuzzifiED versions, CPU/BLAS identity, and thread settings are recorded in provenance_receipt.json and embedded in benchmark_summary.json.",
    "",
    "See benchmark_summary.json, provenance_receipt.json, gate_summary.csv, holdouts.csv, slopes.csv, affine_checks.csv, direct_grid.csv, rb_grid.csv, and the raw stdout/stderr logs in this directory."
)
Set-Content -LiteralPath (Join-Path $OutDir "RESULTS.md") -Value $report -Encoding utf8

$rawLog = @(
    "=== HARNESS ===",
    "outdir=$OutDir",
    "direct_wall_seconds=$($directProcess.wall_seconds)",
    "rb_wall_seconds=$($rbProcess.wall_seconds)",
    "direct_peak_rss_mib=$($directProcess.peak_rss_mib)",
    "rb_peak_rss_mib=$($rbProcess.peak_rss_mib)",
    "cold_speedup=$coldSpeedup",
    "peak_memory_ratio=$peakMemoryRatio",
    "",
    "=== DIRECT STDOUT ===",
    (Get-Content -Raw -LiteralPath $directProcess.stdout_path),
    "=== DIRECT STDERR ===",
    (Get-Content -Raw -LiteralPath $directProcess.stderr_path),
    "=== RB STDOUT ===",
    (Get-Content -Raw -LiteralPath $rbProcess.stdout_path),
    "=== RB STDERR ===",
    (Get-Content -Raw -LiteralPath $rbProcess.stderr_path)
)
Set-Content -LiteralPath (Join-Path $OutDir "raw_run.log") -Value $rawLog -Encoding utf8

Write-Host "Pilot complete: $OutDir"
Write-Host "Result: $($summary.overall_result)"
Write-Host "Cold speedup: $([math]::Round($coldSpeedup, 4))x; peak-memory ratio: $([math]::Round($peakMemoryRatio, 4))"
