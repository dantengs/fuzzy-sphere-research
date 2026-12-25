#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=2
#SBATCH --mem=512M
#SBATCH --job-name=so3_native_abi
#SBATCH --no-requeue
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
set -euo pipefail
umask 077
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -I -B -S - "$@" <<'PY'
import ctypes as c
from hashlib import sha256
import json,os,platform,sys
from pathlib import Path

assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
root = Path.cwd()
assert root.name=="abi1" and root==root.resolve() and os.environ["SLURM_CPUS_PER_TASK"]=="1"
out = {}
for label,digest,nargs,ndim,ncount in (("scalar_norm",sys.argv[1],2,12,4),
                                      ("scale_norm",sys.argv[2],4,24,5)):
    file = root/(label+".so")
    assert file.is_file() and not file.is_symlink()
    assert sha256(file.read_bytes()).hexdigest()==digest
    action = getattr(c.CDLL(str(file)),label)
    action.argtypes = [c.c_int]*nargs + [c.POINTER(c.c_double),c.c_size_t,
                                      c.POINTER(c.c_uint64),c.c_size_t]
    action.restype = c.c_int
    buf = (c.c_double*ndim)()
    counts = (c.c_uint64*ncount)()
    # Deliberately impossible n=0. The native implementation must reject
    # the size before constructing operators or returning any matrix.
    result = action(*([0]*nargs),buf,ndim,counts,ncount)
    assert result==2 and not any(buf) and not any(counts)
    out[label]=dict(sha256=digest,rejected_invalid_size=True)
with (root/"status.json").open("x",encoding="ascii") as f:
    json.dump(dict(job=os.environ["SLURM_JOB_ID"],node=platform.node(),checks=out),f,sort_keys=True)
PY
