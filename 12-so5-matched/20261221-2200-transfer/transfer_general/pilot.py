"""Single synthetic-vector cost pilot. No curve, spectrum or trajectory is saved."""
import json
import math
import os
from pathlib import Path
import resource
import sys
import time


def topology():
    if not os.environ.get("SLURM_JOB_ID") or os.environ.get("SLURM_CPUS_PER_TASK") != "256":
        raise RuntimeError("need the approved 256-physical-core Slurm allocation")
    cores = set()
    for cpu in os.sched_getaffinity(0):
        path = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        cores.add(tuple(int((path/k).read_text()) for k in ("physical_package_id", "core_id")))
    if len(cores) != 256 or len({socket for socket,_ in cores}) != 2:
        raise RuntimeError("wrong CPU affinity or hardware")
    return len(cores)


def one_step(path):
    cores = topology()  # before OpenMP pins the calling thread
    import numpy as np
    from discrete import Transfer
    dt = .04
    start = time.perf_counter()
    kernel = Transfer(8,0,dt,cores)
    dim = kernel.dim
    if dim != 44916498:
        raise RuntimeError("dimension mismatch")
    # Synthetic dense, complex, no dependence on any physical state or label.
    # Regenerate each small block for verification instead of retaining a copy.
    def parts():
        for a in range(0, dim, 32768):
            b = min(a+32768, dim)
            k = np.arange(a,b,dtype=np.int64)
            x = (k%251-125)+1j*((k*17+11)%257-128)
            yield slice(a,b), x
    v = np.empty(dim,dtype=np.complex128)
    for sl,x in parts():
        v[sl] = x
    n0 = np.linalg.norm(v)
    v /= n0
    ready = time.perf_counter()
    cpu = time.process_time()
    kernel.advance(v)  # the sole centered, unscaled palindromic transfer
    elapsed = time.perf_counter()-ready
    cpu = time.process_time()-cpu
    overlap = sum(np.vdot(x/n0,v[sl]) for sl,x in parts())
    size = np.linalg.norm(v)
    # Local A has eigenvalues -2,0,1/2,3. Singular-value bounds multiply,
    # and the full palindrome is positive Hermitian. sum rho^2 = 2*n-1.
    low, high = math.exp(-3*dt*15), math.exp(2*dt*15)
    tol = 1.e-9
    checks = dict(finite=bool(np.isfinite(v).all()),
                  hermitian=bool(abs(overlap.imag)<=tol),
                  positive=bool(low-tol<=overlap.real<=high+tol),
                  bounded=bool(low-tol<=size<=high+tol))
    result = dict(passed=all(checks.values()), checks=checks, cores=cores, steps=1,
                  setup_s=ready-start, step_s=elapsed, step_cpu_s=cpu,
                  peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with path.open("x") as f:
        json.dump(result,f,allow_nan=False)
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    one_step(Path(sys.argv[1]))
