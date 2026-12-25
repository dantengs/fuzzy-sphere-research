<#
.SYNOPSIS
    Run DQCP_PQMC PyTorch FP64 GPU tests and benchmarks on Google Colab via google-colab-cli in WSL2,
    with guaranteed VM teardown (stop) in a finally block to halt Compute Unit billing.

.EXAMPLE
    .\scripts\run_colab_cli_gpu.ps1 -Gpu T4
    .\scripts\run_colab_cli_gpu.ps1 -Gpu A100 -ExtraBenchArgs "--require-fp64-gpu"
    .\scripts\run_colab_cli_gpu.ps1 -Gpu H100 -ExtraBenchArgs "--require-fp64-gpu"
#>
[CmdletBinding()]
param(
    [ValidateSet("T4", "L4", "G4", "A100", "H100")]
    [string]$Gpu = "T4",

    [string]$Session = "",

    [string]$Auth = "adc",

    [string]$WslDistro = "Ubuntu-24.04",

    [string]$ColabBin = "/home/researcher/.local/bin/colab",

    [string]$OutDir = "",

    [string]$ExtraBenchArgs = "--auto-tier",

    [switch]$SkipTests,

    [switch]$KeepSession
)

$ErrorActionPreference = "Stop"

$RepoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$GpuLower = $Gpu.ToLowerInvariant()
if (-not $Session) {
    $Session = "dqcp-$GpuLower"
}
if (-not $OutDir) {
    $OutDir = Join-Path $RepoRoot "results\gpu_${GpuLower}_benchmark"
} elseif (-not [System.IO.Path]::IsPathRooted($OutDir)) {
    $OutDir = Join-Path $RepoRoot $OutDir
}
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null

function Convert-ToWslPath([string]$WinPath) {
    $full = [System.IO.Path]::GetFullPath($WinPath)
    if ($full -match '^([A-Za-z]):\\(.*)$') {
        $drive = $Matches[1].ToLowerInvariant()
        $rest = $Matches[2] -replace '\\', '/'
        return "/mnt/$drive/$rest"
    }
    throw "Cannot convert path to WSL mount path: $WinPath"
}

function Invoke-WslBash([string]$Command) {
    & wsl -d $WslDistro -- bash -lc $Command
    if ($LASTEXITCODE -ne 0) {
        throw "WSL command failed with exit code $LASTEXITCODE"
    }
}

$TempDir = Join-Path ([System.IO.Path]::GetTempPath()) ("dqcp_colab_" + [guid]::NewGuid().ToString("N").Substring(0, 8))
New-Item -ItemType Directory -Force -Path $TempDir | Out-Null
$BundleWin = Join-Path $TempDir "dqcp_gpu_src.tar.gz"
$RemoteScriptWin = Join-Path $TempDir "run_remote_gpu.py"

try {
    Write-Host "[local] Packing source bundle -> $BundleWin"
    $packCode = @'
import sys, tarfile
from pathlib import Path

root = Path(sys.argv[1])
out_path = Path(sys.argv[2])
files = sorted((root / "so5_sphere_qmc").glob("*.py"))
files.append(root / "scripts" / "benchmark_gpu_a100.py")
files.append(root / "results" / "tcc_reference" / "tcc_unified_N5_12.json")
with tarfile.open(out_path, "w:gz") as tf:
    for f in files:
        if not f.exists():
            raise FileNotFoundError(f"Missing required bundle file: {f}")
        tf.add(f, arcname=f.relative_to(root).as_posix())
print(f"Packed {len(files)} files ({out_path.stat().st_size} bytes)")
'@
    python -c $packCode $RepoRoot $BundleWin
    if ($LASTEXITCODE -ne 0) { throw "Failed to pack source bundle." }

    $runTestsPy = if ($SkipTests) { "False" } else { "True" }
    $benchArgsEsc = $ExtraBenchArgs.Replace('\', '\\').Replace('"', '\"')
    $remotePy = @"
import os, shlex, shutil, subprocess, sys, tarfile
from pathlib import Path

BUNDLE = Path("/content/dqcp_gpu_src.tar.gz")
WORKDIR = Path("/content/dqcp_pqmc")
OUTDIR = WORKDIR / "results" / "gpu_benchmark"

if WORKDIR.exists():
    shutil.rmtree(WORKDIR)
WORKDIR.mkdir(parents=True, exist_ok=True)
with tarfile.open(BUNDLE, "r:gz") as tf:
    tf.extractall(WORKDIR)

env = os.environ.copy()
env.update(
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    NUMEXPR_NUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONUNBUFFERED="1",
)

def run_streamed(cmd, *, cwd=None, env=None, check=True):
    proc = subprocess.Popen(
        cmd, cwd=cwd, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        print(line, end="", flush=True)
    rc = proc.wait()
    if check and rc != 0:
        raise subprocess.CalledProcessError(rc, cmd)
    return rc

run_streamed(["nvidia-smi"], check=False)
import torch
if not torch.cuda.is_available():
    raise RuntimeError("CUDA unavailable on remote Colab runtime.")
props = torch.cuda.get_device_properties(0)
print(f"[remote] GPU={props.name} VRAM={props.total_memory / 1024**3:.2f} GiB", flush=True)

if $runTestsPy:
    run_streamed(
        [sys.executable, "-B", "-m", "unittest", "so5_sphere_qmc.test_torch_gpu", "-v"],
        cwd=str(WORKDIR), env=env, check=True,
    )

OUTDIR.mkdir(parents=True, exist_ok=True)
cmd = [
    sys.executable, "-u", "scripts/benchmark_gpu_a100.py",
    "--device", "cuda", "--out-dir", str(OUTDIR),
] + shlex.split("$benchArgsEsc")
run_streamed(cmd, cwd=str(WORKDIR), env=env, check=True)
"@
    Set-Content -Path $RemoteScriptWin -Value $remotePy -Encoding UTF8

    $BundleWsl = Convert-ToWslPath $BundleWin
    $RemoteScriptWsl = Convert-ToWslPath $RemoteScriptWin
    $OutJsonWsl = Convert-ToWslPath (Join-Path $OutDir "${GpuLower}_benchmark_results.json")
    $OutMdWsl = Convert-ToWslPath (Join-Path $OutDir "$($Gpu.ToUpperInvariant())_BENCHMARK_REPORT.md")

    Write-Host "[local] Checking Colab CLI auth and active sessions..."
    Invoke-WslBash "$ColabBin --auth $Auth whoami && $ColabBin --auth $Auth usage && $ColabBin --auth $Auth sessions"

    $sessionCreated = $false
    try {
        Write-Host "[local] Provisioning Colab GPU runtime: session=$Session gpu=$Gpu"
        Invoke-WslBash "$ColabBin --auth $Auth new -s '$Session' --gpu '$Gpu'"
        $sessionCreated = $true

        Invoke-WslBash "$ColabBin --auth $Auth status -s '$Session'"
        Invoke-WslBash "$ColabBin --auth $Auth upload -s '$Session' '$BundleWsl' /content/dqcp_gpu_src.tar.gz"
        Invoke-WslBash "$ColabBin --auth $Auth exec -s '$Session' --timeout 0 -f '$RemoteScriptWsl'"
        Invoke-WslBash "$ColabBin --auth $Auth download -s '$Session' /content/dqcp_pqmc/results/gpu_benchmark/a100_benchmark_results.json '$OutJsonWsl'"
        Invoke-WslBash "$ColabBin --auth $Auth download -s '$Session' /content/dqcp_pqmc/results/gpu_benchmark/A100_BENCHMARK_REPORT.md '$OutMdWsl'"
        Write-Host "[local] Downloaded results to $OutDir"
    }
    finally {
        if ($sessionCreated -and -not $KeepSession) {
            Write-Host "[local] Stopping Colab session '$Session' to halt billing..."
            & wsl -d $WslDistro -- bash -lc "$ColabBin --auth $Auth stop -s '$Session' || true; $ColabBin --auth $Auth sessions; $ColabBin --auth $Auth usage"
        }
    }
}
finally {
    if (Test-Path $TempDir) {
        Remove-Item -Recurse -Force $TempDir -ErrorAction SilentlyContinue
    }
}
