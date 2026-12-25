"""Replay only registered sweeps and retain every run. No data-dependent selection."""
from pathlib import Path
from statistics import median
import json
import os
import subprocess
import sys

import numpy as np
from frontend import archive

base=Path("score/fresh01")
job=Path("pqmeasure/overlap")/("job-"+os.environ["SLURM_JOB_ID"])
sealed=job/"sealed"
bin_dir=Path(sys.argv[1])
blas=sys.argv[2]
host=os.environ["SLURMD_NODENAME"]
ordinary=host=="example-node-384-0"


def check(ok, label):
    if not ok:
        raise RuntimeError(label)


evidence=Path("estats/replay/job-43214/sealed/evidence.json")
check(archive.digest(evidence)=="a9f540627988484d9ca136335aa7e61c05efab2976a32071ad0c6b1a9fe3e285","replay seal")
e=json.loads(evidence.read_text())
check(len(e)==1 and e[0]["report"]["passed"],"frozen target")
chain,t=(0,0) if ordinary else (e[0]["target"]["chain"],e[0]["target"]["t"])
folder=base/"chains"/str(chain)
resource=json.loads((base/"aggregate/meta.json").read_text())["resources"][chain]
source=resource["source"]
check(resource["node"].split(".")[0]==host==os.uname().nodename.split(".")[0],"host")
receipt,data=archive.generation(folder)
check(receipt["sha256"]==source["checkpoint_sha256"] and receipt["measurements"]==288,"checkpoint")
for k in ("run_id","generation","binary_sha256","blas_sha256","attempt","input_sha256"):
    check(receipt[k]==source[k], "receipt "+k)
check(archive.digest(folder/"input.bin")==source["input_sha256"] and
      archive.digest(blas)==source["blas_sha256"] and
      archive.digest("solver")==source["binary_sha256"], "runtime")
hist={k:data[k] for k in ("accepted","collective_accept","weight_midpoint","slice_steps",
                          "collective_step","rng_words","field_sha256","target","reweight")}
hist.update(cut=np.array([1024+2*t],dtype="<i4"),ordinary=np.array([ordinary],dtype="<i4"))
archive.atomic(sealed/"history.bin", archive.pack(hist))
archive.write_json(sealed/"source.json", dict(receipt=receipt,chain=chain,t=t))


def run(binary,name,full=False):
    trace=sealed/(binary+".bin") if full else "-"
    seed=sealed/"start.bin"
    create=full and binary=="ref"
    if not create:
        check(archive.digest(seed)==start_digest,"cached input changed")
    raw=subprocess.check_output([bin_dir/binary,folder/"input.bin",sealed/"history.bin",
                                 blas,seed,trace,"create" if create else "load"])
    result=json.loads(raw)
    archive.write_json(job/(name+".json"),result)
    return result


ref=run("ref","check-ref",True)
start_digest=archive.digest(sealed/"start.bin")
for mode in ("shadow","fast"):
    actual=run(mode,"check-"+mode,True)
    check(archive.digest(sealed/(mode+".bin"))==archive.digest(sealed/"ref.bin"),"byte comparison")
    check(actual["replays"]==ref["replays"] and not actual["mismatches"],"shadow mismatch")
    check(ref["profile"]["svd_calls"]-actual["profile"]["svd_calls"]==
          (actual["passes"] if mode=="fast" else 0),"SVD count")
print("BYTEWISE_OK",flush=True)
times={"ref":[],"fast":[]}
for i in range(7):
    for mode in (("ref","fast") if i%2==0 else ("fast","ref")):
        times[mode].append(run(mode,"round-%d-%s"%(i,mode)))


def stats(rows):
    return dict(elapsed_ms=1000*median(x["elapsed_s"] for x in rows),
                local_ms=1000*median(x["profile"]["local_s"] for x in rows),
                peak_kib=max(x["peak_kib"] for x in rows))


a,b=stats(times["ref"]),stats(times["fast"])
ratio={k:a[k]/b[k] for k in ("elapsed_ms","local_ms")}
archive.write_json(job/"summary.json",dict(original=a,candidate=b,ratio=ratio,ordinary=ordinary,
                    above_gate=min(ratio.values())>=1/.95,bytewise=True))
print("BENCHMARK_OK",flush=True)
