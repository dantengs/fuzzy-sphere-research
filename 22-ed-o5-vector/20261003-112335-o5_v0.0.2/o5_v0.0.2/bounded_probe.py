"""Run one local n=8 operator probe with an actual child-process time limit.

No global configuration or cluster execution. This is a scale probe, not a
solver benchmark. The Julia child is terminated if the wall limit is reached.
"""
from pathlib import Path
import json
import os
import subprocess
import time

ROOT = Path(__file__).resolve().parent
runtime = ROOT / "runtime"
output = ROOT / "results" / "n8_operator.toml"
output.parent.mkdir(exist_ok=True)
env = os.environ.copy()
env.update(JULIA_DEPOT_PATH=";".join((str(runtime / "depot"), str(ROOT.parent / ".julia-depot"),
    env.get("O5_JULIA_DEPOT_CACHE", "E:/CodeXFiles/fuzzy sphere计算优化/.julia-depot"))),
    JULIA_PKG_PRECOMPILE_AUTO="0", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="2")
command = ["E:/CodeXFiles/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe",
    "--startup-file=no", "--compiled-modules=no", "--threads=2", f"--project={runtime}",
    str(ROOT / "run_so3lver.jl"), str(output), "8", "0", "0", "0", "0", "12", "operator", "1", "16", "prepared"]
started = time.monotonic()
with output.with_suffix(".log").open("w", encoding="utf-8") as log:
    child = subprocess.Popen(command, env=env, stdout=log, stderr=subprocess.STDOUT,
        creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
    try:
        code = child.wait(timeout=300)
        status = "complete" if code == 0 else "failed"
    except subprocess.TimeoutExpired:
        child.kill()
        code = child.wait()
        status = "timeout"
receipt = dict(status=status, exit_code=code, elapsed_seconds=time.monotonic()-started,
               wall_limit_seconds=300, mode="operator_only_no_eigensolve", command=command)
output.with_suffix(".supervisor.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
print(json.dumps(receipt, ensure_ascii=False))
