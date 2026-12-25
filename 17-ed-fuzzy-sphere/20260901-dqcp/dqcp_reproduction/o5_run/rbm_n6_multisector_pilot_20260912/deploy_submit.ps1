param(
    [Parameter(Mandatory=$true)]
    [ValidateSet("prepare", "test-only", "real")]
    [string]$Mode,
    [string]$RemoteHost = "ResearchCluster",
    [string]$ConfirmRunId = ""
)

$ErrorActionPreference = "Stop"
$runId = "o5_rbm_n6_20260912T082250Z_v3"
$sshExe = "C:\Windows\System32\OpenSSH\ssh.exe"
$scpExe = "C:\Windows\System32\OpenSSH\scp.exe"
$bundleDir = $PSScriptRoot
$jobRoot = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830"
$deployRoot = "$jobRoot/deployments/$runId"
$resultRoot = "$jobRoot/results/$runId"
$manifestName = "deployment_manifest.sha256"
$manifestPath = Join-Path $bundleDir $manifestName
$payloadNames = @(
    "o5_vector_scan.jl",
    "o5_n6_multisector_rbm.jl",
    "o5_rbm_n6_job.sbatch",
    "DESIGN.md",
    "design.json",
    "README.md",
    "deploy_submit.ps1",
    $manifestName
)

function Resolve-PayloadPath {
    param([Parameter(Mandatory=$true)][string]$Name)
    if ($Name -eq "o5_vector_scan.jl") {
        return Join-Path $bundleDir "..\o5_vector_scan.jl"
    }
    return Join-Path $bundleDir $Name
}

function Invoke-Ssh {
    param([Parameter(Mandatory=$true)][string]$Command)
    & $sshExe $RemoteHost $Command
    if ($LASTEXITCODE -ne 0) {
        throw "Remote command failed with exit code $LASTEXITCODE"
    }
}

function Assert-LocalManifest {
    if (-not (Test-Path -LiteralPath $manifestPath -PathType Leaf)) {
        throw "Missing frozen manifest: $manifestPath"
    }
    $expected = @{}
    foreach ($line in Get-Content -LiteralPath $manifestPath) {
        if ($line -notmatch '^([0-9a-f]{64})  ([A-Za-z0-9_.-]+)$') {
            throw "Unsafe manifest line: $line"
        }
        $expected[$Matches[2]] = $Matches[1]
    }
    $expectedNames = @($payloadNames | Where-Object { $_ -ne $manifestName } | Sort-Object)
    $actualNames = @($expected.Keys | Sort-Object)
    if (($expectedNames -join "|") -ne ($actualNames -join "|")) {
        throw "Manifest file set mismatch"
    }
    foreach ($name in $expectedNames) {
        $path = Resolve-PayloadPath -Name $name
        if (-not (Test-Path -LiteralPath $path -PathType Leaf)) {
            throw "Missing payload: $path"
        }
        $actual = (Get-FileHash -Algorithm SHA256 -LiteralPath $path).Hash.ToLowerInvariant()
        if ($actual -ne $expected[$name]) {
            throw "Local hash mismatch: $name"
        }
    }
}

Assert-LocalManifest

if (-not (Test-Path -LiteralPath $sshExe -PathType Leaf)) {
    throw "OpenSSH client not found: $sshExe"
}
if (-not (Test-Path -LiteralPath $scpExe -PathType Leaf)) {
    throw "OpenSSH SCP client not found: $scpExe"
}

if ($Mode -eq "prepare") {
    $temporaryRoot = "$jobRoot/deployments/$runId.prepare.$PID"
    $prepareCommand = "set -euo pipefail; test ! -e '$deployRoot'; test ! -e '$resultRoot'; test ! -e '$temporaryRoot'; mkdir -p '$jobRoot/deployments' '$jobRoot/results'; mkdir '$temporaryRoot'"
    Invoke-Ssh -Command $prepareCommand
    foreach ($name in $payloadNames) {
        $localPath = Resolve-PayloadPath -Name $name
        & $scpExe $localPath "${RemoteHost}:$temporaryRoot/$name"
        if ($LASTEXITCODE -ne 0) {
            throw "SCP failed for $name; fail-closed staging remains at $temporaryRoot"
        }
    }
    $publishCommand = "set -euo pipefail; cd '$temporaryRoot'; sha256sum --strict -c '$manifestName'; chmod 700 o5_rbm_n6_job.sbatch; cd ..; mv -T '$temporaryRoot' '$deployRoot'; test ! -e '$resultRoot'; echo prepared='$deployRoot'"
    Invoke-Ssh -Command $publishCommand
    exit 0
}

$remoteProject = "$jobRoot/project"
$remoteDepot = "/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
$remoteJulia = "/cluster/releases/current/software/julia/1.11.7/bin/julia"
$expectedProject = "906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514"
$expectedManifest = "228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d"
$expectedProduction = "16750f5b91f8ec99a4eabb1e5976a20d427d8b43618c47305c62bfd48218e380"
$commonChecks = "test -d '$deployRoot'; test ! -L '$deployRoot'; test ! -e '$resultRoot'; cd '$deployRoot'; sha256sum --strict -c '$manifestName'; test `$(sha256sum '$remoteProject/Project.toml' | awk '{print `$1}') = '$expectedProject'; test `$(sha256sum '$remoteProject/Manifest.toml' | awk '{print `$1}') = '$expectedManifest'; test `$(sha256sum '$deployRoot/o5_vector_scan.jl' | awk '{print `$1}') = '$expectedProduction'; test -x '$remoteJulia'; test -d '$remoteDepot'; command -v sbatch >/dev/null; command -v squeue >/dev/null; grep -Fx '#SBATCH --job-name=o5_rbm_n6_ar2609_11675_v3' o5_rbm_n6_job.sbatch >/dev/null; grep -Fx '#SBATCH --exclude=example-node-384-4' o5_rbm_n6_job.sbatch >/dev/null"

if ($Mode -eq "test-only") {
    $testCommand = "$commonChecks; test ! -e '$deployRoot/test_only_receipt.txt'; { date -u +tested_utc=%Y-%m-%dT%H:%M:%SZ; echo run_id='$runId'; echo host=`$(hostname -s); if type module >/dev/null 2>&1; then module -t list 2>&1 || true; else echo module_command_unavailable; fi; env JULIA_DEPOT_PATH='$remoteDepot' JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 '$remoteJulia' --startup-file=no --compiled-modules=no --threads=1 --project='$remoteProject' -e 'using FuzzifiED,LinearAlgebra; VERSION==v`"1.11.7`" || error(VERSION); Base.pkgversion(FuzzifiED)==v`"1.3.0`" || error(Base.pkgversion(FuzzifiED)); BLAS.set_num_threads(1); BLAS.get_num_threads()==1 || error(`"BLAS threads`"); println(`"julia=`",VERSION,`" fuzzified=`",Base.pkgversion(FuzzifiED),`" blas=`",BLAS.vendor())'; squeue --me --noheader --format='%i|%T|%j|%R'; sbatch --test-only '$deployRoot/o5_rbm_n6_job.sbatch'; } > '$deployRoot/test_only_receipt.txt.tmp' 2>&1; mv -T '$deployRoot/test_only_receipt.txt.tmp' '$deployRoot/test_only_receipt.txt'; cat '$deployRoot/test_only_receipt.txt'"
    Invoke-Ssh -Command "set -euo pipefail; $testCommand"
    exit 0
}

if ($ConfirmRunId -ne $runId) {
    throw "Real submission requires -ConfirmRunId $runId"
}
$realCommand = "$commonChecks; test -s '$deployRoot/test_only_receipt.txt'; test ! -e '$deployRoot/submission_receipt.txt'; job_id=`$(sbatch --parsable '$deployRoot/o5_rbm_n6_job.sbatch'); test -n x`$job_id; { date -u +submitted_utc=%Y-%m-%dT%H:%M:%SZ; echo run_id='$runId'; echo job_id=`$job_id; echo command=sbatch_o5_rbm_n6_job.sbatch; } > '$deployRoot/submission_receipt.txt.tmp'; mv -T '$deployRoot/submission_receipt.txt.tmp' '$deployRoot/submission_receipt.txt'; cat '$deployRoot/submission_receipt.txt'"
Invoke-Ssh -Command "set -euo pipefail; $realCommand"
