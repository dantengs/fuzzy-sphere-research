#!/bin/bash
set -euo pipefail
cd "$1"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/featE-release/src"
py=/scratch/researcher/venv_dqcp_v2/bin/python
blas="$PWD/runtime/libscipy_openblas64_-99b71e71.so"
root="$PWD/data/feat-campaign"
(cd data; sha256sum --quiet -c ../verified.sha256)
"$py" -B -m frontend.campaign "$PWD/featE-release" "$blas" "$root" "$PWD/feat_plan.json" --analyze > data/feat-aggregate.json
"$py" -B - <<'PY'
import json,os,sys
from pathlib import Path
from frontend.archive import write_json,generation,digest
from frontend.analysis import analyze
from frontend.compact import compact
from tests.performance import fingerprints
import numpy as np
d=Path("data")
read=lambda p:json.loads(p.read_bytes())
a=read(d/"feat-aggregate.json")
assert not sys.flags.optimize and a["points"]==read(d/"feat-preflight.json")["points"]
exe=digest("featE-release/build/dqcp_cpu")
out=dict(job=os.getenv("SLURM_JOB_ID"),binary=exe,campaign={},confirmed={},stages={},analysis_sha256=digest(d/"feat-aggregate.json"))
for n in (8,12,16):
 c=read(d/f"feat-confirm-{n}.json")
 ab=read(d/f"feat-perf-{n}/performance.json")
 assert c['passed'] and c['binaries']['final']==exe and c['expected_sha256']==digest(d/f"feat-perf-{n}/performance.json")
 assert ab['passed'] and not ab['runs']['shadow'][0]['solver']['sampling_profile']['r_shadow_mismatches']
 out['confirmed'][n]=c['medians']
for point,r in a["reports"].items():
 assert r["n_chains"]==3 and r["jackknife"]=="WHOLE_CHAIN"
 cs=r["combined"]
 for k,v in cs["covariance_factors"].items():
  se=(cs["connected"][k[10:]] if k.startswith("connected.") else cs[k])["se"]
  for comp in ("real","imag"):
   assert np.allclose(se[comp],np.linalg.norm(np.array(v[comp]),axis=0),atol=1.e-13,rtol=1.e-13)
 paths=[]
 for i in range(3):
  src=d/"feat-campaign"/point/("chain-"+str(i))
  dst=d/"feat-pack"/point/("chain-"+str(i))
  compact(src,dst)
  paths.append(dst)
 assert analyze(paths)==r
 out["campaign"][point]=dict(chains=r["n_chains"],measurements=r["measurements"],jackknife=r["jackknife"],
                             compact_identical=True,factors_consistent=True,streams=[c['run_id'] for c in r['chains']])
for stage in ["featA","featB","featC","featD","featE"]:
 root=d/stage
 b=read(root/"benchmark.json")
 assert b["passed"]
 out["stages"][stage]={}
 for name in ("tiny","n8_probe"):
  key=name+"-full-regular"
  receipt,arrays=generation(Path(b["folder"])/key)
  _,other=generation(d/"feat-campaign"/name/"chain-0")
  assert fingerprints(arrays)==fingerprints(other)
  out["stages"][stage][name]=dict(arrays=len(arrays),identical=True,maximum_eps=b["cases"][key]["cpp"]["scaled_in_eps"][0])
 assert read(root/"physics.json")["status"]=="PASS" and read(root/"boundary.json")["passed"]
assert read(d/"featE/validation.json")["passed"]
assert read(d/"feat-legacy/diag.json")["spot_exact"]
assert all(read(p)["measurement_digests_verified"] for p in (d/"featE").glob("replay-*/replay.json"))
out["passed"]=True
write_json(d/"feat-check.json",out)
print("PASS all stages, all 6 compressed chains, joint analysis, factor consistency")
PY
