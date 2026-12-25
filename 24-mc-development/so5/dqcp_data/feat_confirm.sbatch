#!/bin/bash
set -euo pipefail
cd "$1"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/featD-release/src"
(cd featD-release; sha256sum -c freeze.sha256 --quiet)
(cd feat-variants; sha256sum -c checksums --quiet)
/scratch/researcher/venv_dqcp_v2/bin/python -B - <<'PY'
import os,json,sys
from pathlib import Path
from tempfile import TemporaryDirectory
from statistics import median
from frontend.archive import digest, generation, write_json
from frontend.run import launch
from tests.performance import fingerprints
n=int(os.environ["SLURM_ARRAY_TASK_ID"])
d=Path("data")
ref=json.loads((d/f"feat-perf-{n}/performance.json").read_bytes())
blas=Path("runtime/libscipy_openblas64_-99b71e71.so")
assert ref["passed"] and digest(blas)==ref["blas"] and not sys.flags.optimize
binaries=dict(baseline=Path("feat-variants/cpu-0-0"),final=Path("featD-release/build/dqcp_cpu"))
if n==16: binaries["dynamic"]=Path("feat-variants/dynamic")
runs={k:[] for k in binaries}
order=list(binaries)
report=dict(job=os.environ["SLURM_JOB_ID"],n=n,binaries={k:digest(p) for k,p in binaries.items()},expected_sha256=digest(d/f"feat-perf-{n}/performance.json"),runs=runs,passed=False)
out=d/f"feat-confirm-{n}.json"
for i in range(3):
 for name in order[i%len(order):]+order[:i%len(order)]:
  with TemporaryDirectory(dir=d) as tmp:
   path=Path(tmp)/"chain"
   launch(ref["config"],path,binaries[name],blas)
   receipt,raw=generation(path)
   actual=fingerprints(raw)
   bad=sorted(k for k in set(actual)|set(ref["arrays"]) if actual.get(k)!=ref["arrays"].get(k))
   log=json.loads((path/"logs"/(receipt["attempt"]+".json")).read_text())
   runs[name].append(dict(solver=log["solver"],max_rss_kib=log["max_rss_kib"],wall_s=log["wall_s"],mismatches=bad,arrays=len(actual)))
   write_json(out,report)
   assert log["status"]=="COMPLETE" and not bad and receipt["binary_sha256"]==report["binaries"][name] and receipt["input_sha256"]==ref["runs"]["baseline"][0]["input_sha256"],bad
report["medians"]={name:{key:median(row["solver"][key] for row in rows) for key in ("elapsed_s","sampling_s","green_s","measurement_s","checkpoint_s")} for name,rows in runs.items()}
print(n,report["medians"])
report["passed"]=True
write_json(out,report)
PY
