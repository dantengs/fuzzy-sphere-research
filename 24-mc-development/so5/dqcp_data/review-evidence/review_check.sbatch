#!/bin/bash
set -eu
cd "$1"
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/review2-release/src" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd data && sha256sum --quiet -c ../verified.sha256)
/scratch/researcher/venv_dqcp_v2/bin/python -B - <<'PY'
import sys,json,os,subprocess,tempfile
from pathlib import Path
from frontend.analysis import analyze
from frontend.archive import generation,digest,write_json
assert not sys.flags.optimize
def obj(p):return json.loads(Path(p).read_text())
d=Path("data")
r=Path("review2-release")
a=d/"review-run/chain-0"
b=d/"review2/trials-0m372drn/n8_probe-full-regular"
u,x=generation(a)
v,y=generation(b)
audit=obj(next((a.parent/"audit").glob("*.json")))
log=obj(a/"logs"/(u["attempt"]+".json"))
assert audit["release_sha256"]==log["snapshot"]==digest(r/"freeze.sha256")
assert audit["config_sha256"]==log["config_sha256"]==digest(r/"src/configs/n8_probe.json")
assert audit["chain_ids"]==[0] and log["exit_code"]==0
assert u["implementation"]==v["implementation"]=="cpp17-chain/3"
assert u["sha256"]==v["sha256"]==obj(d/"review2/benchmark.json")["cases"]["n8_probe-full-regular"]["receipt"]["sha256"]
assert u["input_sha256"]==v["input_sha256"]==digest(a/"input.bin")==digest(b/"input.bin")
assert (a/"input.bin").read_bytes()==(b/"input.bin").read_bytes()
assert (a/"checkpoints/2/state.bin").read_bytes()==(b/"checkpoints/2/state.bin").read_bytes()
assert x.keys()==y.keys()
assert all(x[k].shape==y[k].shape and x[k].dtype==y[k].dtype and x[k].tobytes()==y[k].tobytes() for k in x)
result=dict(job=os.environ["SLURM_JOB_ID"],exact_arrays=len(x),arrays=sorted(x),receipt=u,snapshot=log["snapshot"],config=log["config_sha256"],exact_state_files=True,exact_input_files=True)
old=d/"analysis8"
blas=Path("runtime/libscipy_openblas64_-99b71e71.so")
for key,exe,inp,expect in [("old_reading_new",Path("v5/build/dqcp_cpu"),a/"input.bin","invalid dtype or dimensions for integers"),
                            ("new_reading_old",r/"build/dqcp_cpu",old/"input.bin","missing implementation revision")]:
    with tempfile.TemporaryDirectory(dir=d) as out:
        p=subprocess.run([exe,inp,out,blas,"mismatch",digest(inp),"--stop-after","1"],capture_output=True,text=True)
        print(key,p.returncode,p.stderr)
        assert p.returncode!=0 and expect in p.stderr and not (Path(out)/"checkpoints").exists()
        result[key]=dict(exe_sha256=digest(exe),input_sha256=digest(inp),exit_code=p.returncode,error=p.stderr,checkpoints=False)
assert analyze([old])==obj(d/"verified8/analysis-0.json")
assert analyze([a])==obj(a.parent/"analysis-0.json")
result.update(old_analysis_equal=True,new_analysis_equal=True,prior_archive_hashes_verified=True,passed=True)
write_json(d/"review-check.json",result)
print("PASS: exact raw arrays",len(x),"old and new analyses reproduced; cross-version inputs rejected")
PY
