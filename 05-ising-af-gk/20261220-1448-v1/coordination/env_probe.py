"""Infrastructure-only compute-node probe; no model or physical inputs."""
import hashlib
import importlib
import json
import os
from pathlib import Path
import platform
import shutil
import sys
import sysconfig
import time

sys.path.extend([
    "/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages",
    sysconfig.get_path("purelib"),
    sysconfig.get_path("platlib"),
])

def main():
    result = {
        "kind": "infrastructure_only",
        "hostname": platform.node(),
        "python": platform.python_version(),
        "python_executable": sys.executable,
        "job_id": os.environ.get("SLURM_JOB_ID"),
        "cpus_per_task": os.environ.get("SLURM_CPUS_PER_TASK"),
        "tools": {k: shutil.which(k) for k in ("g++", "make", "tar", "sha256sum")},
        "usr_bin_time": Path("/usr/bin/time").is_file(),
        "wait4_available": hasattr(os, "wait4"),
        "packages": {},
        "thread_environment": {k: os.environ.get(k) for k in
            ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
    }
    for name in ("numpy", "scipy", "cryptography"):
        module = importlib.import_module(name)
        result["packages"][name] = {"version": module.__version__, "path": module.__file__}
    directory = Path(__file__).resolve().parent
    probe = directory / ("write_probe_" + str(os.getpid()))
    payload = b"infrastructure-only-atomic-write-probe\n"
    probe.write_bytes(payload)
    result["write_readback_ok"] = probe.read_bytes() == payload
    result["probe_digest"] = hashlib.sha256(payload).hexdigest()
    probe.unlink()
    result["completed_unix"] = time.time()
    target = directory / "environment.json"
    temporary = target.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2) + "\n")
    temporary.replace(target)
    print(json.dumps({"status": "COMPLETE", "kind": "infrastructure_only", "job_id": result["job_id"]}))

if __name__ == "__main__":
    main()
