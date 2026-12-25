"""One off-cycle restart with a byte-for-byte check of all logical arrays."""
import sys,os,tempfile,json
from pathlib import Path
from frontend import archive, config
from frontend.run import launch
from frontend.frozen import worker_tables
from tests.benchmark import compare

root=Path(sys.argv[1])
phase=root/"pilot"
pin=(root/"pilot.pin").read_text().strip()
source=phase/"runs/pilot_deep/chain-0"
binding=json.loads((source/"input.json").read_bytes())
cfg=binding["config"]
release=phase/"release"
assert archive.digest(release/"freeze.sha256")==pin
tables=worker_tables(release,pin,"pilot_deep",0)
exe=release/"build/dqcp_cpu"
blas=Path(sys.argv[2])
ref,expected=archive.generation(source)
stop=cfg['warmup']+cfg['measure_every']
assert stop%cfg['checkpoint_every'] and cfg['trace']==0
with tempfile.TemporaryDirectory() as folder:
    f=Path(folder)/"check"
    launch(cfg,f,exe,blas,extra=["--stop-after",stop],frozen=tables)
    mid,partial=archive.generation(f)
    assert mid["sweep"]==stop and mid["measurements"]==1
    launch(cfg,f,exe,blas,frozen=tables)
    r,actual=archive.generation(f)
    log=json.loads((f/"logs"/(r["attempt"]+".json")).read_bytes())
    assert log["status"]=="COMPLETE" and log["solver"]["resumed"]==stop
    check=compare(actual,expected,set(actual)|set(expected),bitwise=True)
    passed=check["passed"] and r["sha256"]==ref["sha256"] and ref["input_sha256"]==r["input_sha256"]
    archive.write_json(root/"restart.json",dict(job=os.getenv("SLURM_JOB_ID"),original=ref,partial=mid,
        final=r,solver=log["solver"],arrays=check,passed=passed))
    assert passed
    print("restart PASS",stop,check['exact'],ref["sha256"])
