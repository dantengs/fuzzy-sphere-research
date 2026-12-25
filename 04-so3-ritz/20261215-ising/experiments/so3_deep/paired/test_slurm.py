"""Run committed artificial matrices on one normal CPU with the trial packages."""
import base64
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
TARGET="ResearchCluster"
REMOTE=r"""
import os, base64, json, sys, tempfile, traceback
from hashlib import sha256
from pathlib import Path
assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode
assert os.environ["SLURM_CPUS_PER_TASK"]=="1"
sys.path.insert(0,"/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages")
print("JOB",os.environ["SLURM_JOB_ID"])
for key in ("OPENBLAS","OMP","MKL","VECLIB","BLIS","NUMEXPR"):
    os.environ[key+"_NUM_THREADS"]="1"
os.environ["VECLIB_MAXIMUM_THREADS"]="1"
with tempfile.TemporaryDirectory(prefix="so3-unit-",dir="/tmp") as t:
    location=Path(t)
    sys.path.insert(0,t)
    for k,v in blobs.items():
        path=location/Path(k).name
        src=base64.b64decode(v,validate=True)
        assert sha256(src).hexdigest()==hashes[k] and not path.exists()
        path.write_bytes(src)
    try:
        os.environ["OPENBLAS_CORETYPE"]="Haswell"
        import numpy,scipy,synthetic_matrix
        from threadpoolctl import threadpool_info
        assert numpy.__version__=="2.0.2" and scipy.__version__=="1.13.1"
        assert Path(synthetic_matrix.__file__).parent==location
        synthetic_matrix.run()
        libs=[lib for lib in threadpool_info() if lib["user_api"]=="blas"]
        assert libs and all(lib["num_threads"]==1 and lib.get("architecture")=="Haswell" for lib in libs)
        assert all(sha256((location/Path(k).name).read_bytes()).hexdigest()==v for k,v in hashes.items())
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[(Path(t.filename).name,t.lineno)
                                           for t in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
"""


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],check=True,cwd=ROOT,
                          capture_output=True).stdout


def run(tag):
    assert sys.flags.isolated and sys.flags.dont_write_bytecode and __debug__
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    commit=git("rev-parse","HEAD").decode().strip()
    assert re.fullmatch(r"matrix[1-9][0-9]*",tag)
    dest=HERE/"tests"/(tag+".json")
    assert not dest.exists()
    common="experiments/so3_deep/paired/"
    testbed=[common+k+".py" for k in ("synthetic_matrix","check_diagnostics","check_draw","check_joint",
                                      "verify_ritz","paired_audit","decision")]
    testbed.extend("so3_deep/paired/"+k+".py" for k in ("joint","measure","solve"))
    testbed.append("so3_deep/capped/spectrum.py")
    hashes={}
    blobs={}
    for path in [*testbed,common+"test_slurm.py"]:
        src=git("cat-file","blob",commit+":"+path)
        assert src==(ROOT/path).read_bytes()
        hashes[path]=hashlib.sha256(src).hexdigest()
        blobs[path]=base64.b64encode(src).decode()
    script=f"blobs={blobs!r}\nhashes={hashes!r}\n"+REMOTE
    cmd=("set -eu; umask 077; ulimit -c 0; srun --partition=normal --job-name=so3_unit "
         "--nodes=1 --ntasks=1 --cpus-per-task=1 --time=10 --mem=2G "
         "--kill-on-bad-exit=1 /usr/bin/python3 -I -B -S -")
    r=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15",TARGET,cmd],
                     cwd=ROOT,input=script.encode("ascii"),capture_output=True)
    lines=r.stdout.decode("ascii").splitlines()
    assert lines and re.fullmatch(r"JOB [0-9]+",lines[0])
    ok=(len(lines)==2 and lines[1]=="PASS fixtures 2580 sector solves 36 rejected" and not r.returncode)
    if not ok:
        assert all(s.startswith(("PASS fixtures","BLOCKED ")) for s in lines[1:])
    receipt=dict(schema="so3-fixture/1",commit=commit,sources=hashes,command=cmd,slurm=lines[0].split()[1],
                 payload=hashlib.sha256(script.encode("ascii")).hexdigest(),messages=lines[1:],
                 stderr=hashlib.sha256(r.stderr).hexdigest(),code=r.returncode,passed=ok)
    dest.parent.mkdir(exist_ok=True)
    with dest.open("x",encoding="ascii",newline="\n") as f:
        json.dump(receipt,f,indent=2,sort_keys=True)
        f.write("\n")
    print(*lines,sep="\n")
    return ok


if __name__=="__main__":
    sys.exit(0 if run(*sys.argv[1:]) else 1)
