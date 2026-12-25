"""Test J source assembly and receipts without running ED, DMRG or a Slurm job."""
import argparse
from hashlib import sha256
import inspect
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import snapshot as j


def require(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def imports(root, experiment):
    """Called only in a disposable interpreter to avoid caching the other package."""
    v4 = root/"v0.4.0"
    native = root.parent/"native" if experiment else root/"v0.3.0/tests"
    sys.path[:0] = list(map(str,(root/"v0.3.0", v4, v4/"tools", native)))
    if experiment:
        sys.path.insert(0,str(v4/"scripts/spin5_j"))
        import bench
        import terminal
        from fsdmrg import ed
        require(bench.sweep is terminal.sweep and ed.lowest is bench.forbidden,
                "guarded J experiment is not isolated")
    from spin_dmrg import joint, sweep
    from fsdmrg import ab
    import native_gemm
    params = inspect.signature(sweep.Sweeps).parameters
    require(("single" in params)==experiment and params["joint"].default is False,
            "unexpected solver signature")
    require(("expanded_cuts" in inspect.signature(sweep.Sweeps.sweep).parameters)==experiment,
            "unexpected central compression option")
    for mod in list(sys.modules.values()):
        name = getattr(mod,"__name__","").split(".")[0]
        if name in ("spin_dmrg","fsdmrg","native_gemm","verify_join","bench","terminal"):
            expected = native if name=="native_gemm" else root
            require(Path(mod.__file__).resolve().is_relative_to(expected),f"wrong import: {mod}")
    print("J overlay" if experiment else "production",sweep.__file__,joint.__file__)


def check(test_imports):
    receipts = j.ARCHIVE/"receipts.sha256"
    require(sha256(receipts.read_bytes()).hexdigest()==
            "ff35f2091fc37d45c1542e1e24720af4e6a67337d0152dcd7c4d122e030882e0",
            "historical receipts changed")
    subprocess.run([sys.executable,"-B",str(j.HERE/"summarize.py")],check=True)
    with TemporaryDirectory(prefix=".j-import-",dir=j.HERE) as scratch:
        dest = Path(scratch)/"isolated"
        j.export(dest)
        files = {p.relative_to(dest).as_posix():p.read_bytes()
                 for p in dest.rglob("*") if p.is_file()}
        require(files==j.sources(),"inconsistent export")
        try:
            j.export(dest)
        except FileExistsError:
            pass
        else:
            raise RuntimeError("reused an existing directory")
        if test_imports:
            for role,root in (("production",j.REPO),("experiment",dest/j.VERSION)):
                subprocess.run([sys.executable,"-B",str(Path(__file__).resolve()),
                                "--probe",role,str(root)],cwd=scratch,check=True,
                               env=dict(os.environ,RUN_ROOT=scratch,OPENBLAS_NUM_THREADS="1",
                                        MKL_NUM_THREADS="1",OMP_NUM_THREADS="1"))
    print("J source export and receipt checks passed")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--imports",action="store_true",help="check both import paths on Linux")
    parser.add_argument("--probe",nargs=2,help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.probe:
        role,path = args.probe
        imports(Path(path),role=="experiment")
    else:
        check(args.imports)
