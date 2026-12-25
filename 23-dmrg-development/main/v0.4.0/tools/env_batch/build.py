"""Build on a compute node using v0.3.0/tests/native_action.sbatch's toolchain."""
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
v = Path(sys.prefix)
if sys.version_info[:2] != (3, 9) or sys.implementation.name != "cpython":
    raise RuntimeError("this prototype targets research-cluster CPython 3.9")
gomp, = (v/"lib/python3.9/site-packages/block2.libs").glob("libgomp-*.so*")
mkl = [v/"lib"/f"libmkl_{x}.so.2" for x in ("intel_lp64", "core", "gnu_thread")]
if (here/"project.so").exists():
    raise FileExistsError("choose a new snapshot")
subprocess.run(["g++", "--version"], check=True)
subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-fopenmp", "-fPIC",
                f"-I{v}/include", "-I/usr/include/python3.9", "-c", "project.cpp",
                "-o", "project.o"], cwd=here, check=True)
subprocess.run(["g++", "-shared", "-Wl,-z,defs", f"-Wl,-rpath,{v}/lib:{gomp.parent}",
                "-Wl,--no-as-needed", "project.o", gomp, *mkl, "/usr/lib64/libpython3.9.so.1.0",
                "-o", "project.so"], cwd=here, check=True)
subprocess.run(["sha256sum", "project.cpp", "project.so", "build.py"], cwd=here, check=True)
