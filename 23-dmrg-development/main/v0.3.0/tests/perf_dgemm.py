"""Dense FP64 calibration, separate from DMRG. No tuning or library replacement."""
import ctypes as c
import json
import os
from pathlib import Path
from statistics import median
from time import perf_counter

import block2  # load the exact LP64 MKL dependencies of the wheel
import numpy as np
import scipy.linalg.blas  # load SciPy's separate LP64 OpenBLAS including its dependencies

from perf_run import physical_cores


def library(pattern):
    paths = {line.split()[-1] for line in Path("/proc/self/maps").read_text().splitlines()
             if pattern in line and "r-xp" in line}
    if len(paths) != 1:
        raise ValueError(paths)
    return c.CDLL(paths.pop())


def measure(lib, a, b, size, repeat):
    y = np.empty_like(a)
    gemm = lib.cblas_dgemm
    gemm.restype = None
    args = (101, 111, 111, size, size, size, c.c_double(1.), c.c_void_p(a.ctypes.data),
            size, c.c_void_p(b.ctypes.data), size, c.c_double(0.), c.c_void_p(y.ctypes.data), size)
    gemm(*args)
    times = []
    for _ in range(5):
        t = perf_counter()
        for _ in range(repeat):
            gemm(*args)
        times.append((perf_counter()-t)/repeat)
    return y, times


def main():
    cores = physical_cores(32)
    if not all(int(Path(f"/sys/devices/system/cpu/cpu{i}/topology/physical_package_id").read_text()) == 1
               for i in os.sched_getaffinity(0)):
        raise ValueError("socket 1 only")
    mkl = library("/libmkl_intel_lp64.so")
    ob = library("/scipy.libs/libopenblas")
    ob.openblas_get_corename.restype = c.c_char_p
    rows = []
    rng = np.random.default_rng(20261222)
    for threads, n, repeat in ((1, 64, 1000), (1, 256, 100), (1, 1024, 2), (32, 3072, 2)):
        mkl.MKL_Set_Num_Threads(threads)
        ob.openblas_set_num_threads(threads)
        if (mkl.MKL_Get_Max_Threads(), ob.openblas_get_num_threads()) != (threads, threads):
            raise ValueError("thread budget")
        a, b = (rng.standard_normal((n, n)) for _ in range(2))
        v = rng.standard_normal(n)
        target = a @ (b @ v)
        outputs = []
        for lib in ([mkl, ob] if len(rows)%4 == 0 else [ob, mkl]):
            y, sec = measure(lib, a, b, n, repeat)
            err = np.linalg.norm(y @ v-target)/np.linalg.norm(target)
            if not err < 1e-11:
                raise ValueError("matrix product mismatch")
            rate = 2*n**3/median(sec)/1e9
            rows.append(dict(n=n, threads=threads, lib=Path(lib._name).name, repeats=repeat,
                             times_s=sec, gflops=rate, nominal_fraction=rate/(threads*2.7*32),
                             projection_error=err))
            outputs.append(y)
        if not np.linalg.norm(outputs[0]-outputs[1]) <= 1e-11*np.linalg.norm(outputs[0]):
            raise ValueError("backend mismatch")
    print(json.dumps(dict(host=os.uname().nodename, cores=cores, rows=rows,
                          openblas_core=ob.openblas_get_corename().decode()), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
