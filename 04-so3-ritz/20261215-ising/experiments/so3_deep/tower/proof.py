"""Verify Git snapshots, ciphertext receipts and authenticated review evidence."""
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign import (HERE, PREFIX, ROOT, RUNNER, PARENT, SCRATCH, d, digest, git,
                      require, snapshot, BASE, GROUPS)

REMOTE = r"""
import io, json, sys, zipfile
from pathlib import Path
from hashlib import sha256

def sha(data):
    return sha256(data).hexdigest()

def read_job(record, label):
    base = Path(record["directory"])
    assert base.resolve() == base and base.name == record["stage"]
    manifest = (base/"manifest.json").read_bytes()
    assert sha(manifest) == record["manifest"]
    doc = json.loads(manifest)
    assert doc["commit"] == record["commit"] and doc["stage"] == record["stage"]
    for p, h in doc["supervisor"].items():
        assert sha((base/p).read_bytes()) == h
    job = doc["jobs"][label]
    rec = record["jobs"][label]
    assert job["reference"] is (job["entry"]=="dipole")
    assert job["entry"] in ("control_worker","dipole")
    if job.get("nodes") is not None:
        assert rec["node"].split(".")[0]==job["nodes"]
    assert rec["state"]=="COMPLETED" and rec["exit_code"]=="0:0"
    folder = base/"scratch"/"so3_blind"/label
    assert engine.freeze(doc, record["manifest"], label) == (folder/"freeze.json").read_bytes()
    assert not list(folder.glob(".private-*"))
    encrypted = engine.payload(folder, rec["receipt"], rec["freeze"])
    with zipfile.ZipFile(io.BytesIO(encrypted)) as z:
        engine.validate_outputs(z, job["expect"], str(rec["id"]), rec["node"], rec["freeze"],
                                sha(engine.task_bytes(label,job)))
        rt = z.read("runtime.json")
        metrics = json.loads(rt)["metrics"]
        assert metrics["numba_threads"] is None
        assert all(lib.get("num_threads")==1 for lib in metrics["blas"] if lib["user_api"]=="blas")
        assert 0 < metrics["peak_kib"] <= job["mem_gib"] * 1024**2
        assert not z.read("worker.log")
        target = job["expect"][0]
        raw = z.read("data/"+target)
        if target=="result.json":
            assert job["expect"]==["result.json","states.npz"]
            assert sha(z.read("data/states.npz"))==json.loads(raw)["vector_hash"]
        else:
            assert job["expect"]==["audit.json"]
    return raw, dict(sha256=sha(raw), receipt=rec["receipt"], runtime=sha(rt),
                     peak_kib=metrics["peak_kib"], cpu_seconds=metrics["user_seconds"]+metrics["system_seconds"])

assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
base = Path.cwd()
assert base.resolve() == Path(review["directory"])
manifest = (base/"manifest.json").read_bytes()
assert sha(manifest) == review["manifest"]
doc = json.loads(manifest)
for p, pin in doc["supervisor"].items():
    assert sha((base/p).read_bytes()) == pin
sys.path.insert(0, str(base/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(review["manifest"]) == doc

job_label, = review["jobs"]
raw,meta = read_job(review,job_label)
a = json.loads(raw)
assert a["verified"] is True and a["schema"]=="so3-dipole/1"
assert a["cases"]==cases and cases["job"]==job_label
rows = a["rows"]
assert [x["n"] for x in rows]==sizes
for item in rows:
    name, = [k for k,v in cases["sources"].items() if v["n"]==item["n"]]
    data,info = read_job(source,name)
    assert sha(data)==cases["sources"][name]["sha256"]
    orig = json.loads(data)
    assert orig["vector_hash"]==item["vector_hash"] and orig["case"]==dict(kind="trial",n=item["n"])
    assert orig["result"]["dim"]==item["basis"]
    for k in ("0","S","J","T"):
        assert orig["result"]["paths"]["S" if k=="0" else k][-1]["roots"][int(k=="S")]==item["energies"][k]
    assert set(item)=={"n","basis","energies","positive","density","flags","difference","unit_difference","vector_hash"}
    validate_moments(item,orig["result"])
assert all(v==v and abs(v)<float("inf") for item in rows for v in item["energies"].values())
evidence=dict(job=job_label,verified=True,sizes=sizes,meta=meta)
if publish:
    assert meta["sha256"]==expected
    evidence["raw"]=raw.decode("ascii")
print(json.dumps(evidence,sort_keys=True))
"""


def offline(step):
    record_file = HERE / "records" / (step+".json")
    rec = d.read(record_file)
    require(rec["stage"] == step and rec["directory"] == PARENT+"/"+step)
    require(rec["cluster"] == "ResearchCluster")
    files, fixed = snapshot(step, rec["commit"])
    folder = SCRATCH / step
    path = folder / "input.tar"
    require(digest(path.read_bytes()) == rec["source_tar"])
    raw = (folder / "manifest.json").read_bytes()
    require(raw == files["manifest.json"] and digest(raw) == rec["manifest"])
    manifest = json.loads(raw)
    require(set(manifest["jobs"]) == set(rec["jobs"]))
    with tarfile.open(path, "r:") as ar:
        require(sorted(ar.getnames()) == sorted(files))
        for obj in ar.getmembers():
            require(obj.isfile() and obj.mode == 0o600)
            with ar.extractfile(obj) as f:
                require(f.read() == files[obj.name])
    d.check_tar(folder / "sealed.tar", rec, manifest)
    label, = manifest["jobs"]
    job = rec["jobs"][label]
    require(job["state"]=="COMPLETED" and job["exit_code"]=="0:0")
    require(job["partition"]=="normal" and job["cpus_per_task"]=="1")
    code=manifest["jobs"][label]["files"]["experiments/so3_mc/n12/cases.json"]
    return rec,fixed,json.loads(files["objects/"+code])


def committed(path):
    raw=path.read_bytes()
    require(raw==git("cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix()))
    return raw


def approved(stage):
    path=HERE/"proofs"/(stage+".json")
    proof=committed(path)
    base=HERE/"reviews"/stage
    r=json.loads(committed(base.with_suffix(".json")))
    require(r["stage"]==stage and r["cleared"] is True and r["proof"]==digest(proof) and
            r["review_sha256"]==digest(committed(base.with_suffix(".md"))))
    return json.loads(proof)


def verify(stage,publish=False):
    stages=d.read(HERE/"plan.json")["stages"]
    review,fixed,cases=offline(stage)
    spec=stages[stage]
    primary,names=GROUPS[spec["source"]]
    source=d.read(HERE.parent/"filtered"/"records"/(primary+".json"))
    require(set(names)==set(cases["sources"]))
    expected=None
    if publish:
        for s in stages:
            gate=approved(s)
            require(gate["verified"] is True and gate["stage"]==s)
            if s==stage:
                expected=gate["meta"]["sha256"]
    sizes=[int(k[-1]) for k in names]
    args=dict(review=review,source=source,sizes=sizes,cases=cases,publish=publish,expected=expected)
    command=("set -eu; umask 077; cd "+PARENT+"/"+stage+
             "; ulimit -c 0; ulimit -v 1572864; timeout 90s nice -n 19 /usr/bin/python3 -B -I -S -")
    program="".join(k+"="+repr(v)+"\n" for k,v in args.items())+(HERE/"moments.py").read_text(encoding="utf-8")+"\n"+REMOTE
    r=subprocess.run(["ssh",*d.SSH,d.TARGET,command],cwd=ROOT,input=program.encode(),
                     timeout=110,capture_output=True,check=True)
    doc=json.loads(r.stdout)
    raw=doc.pop("raw",None)
    require(set(doc)=={"job","sizes","verified","meta"} and doc["verified"] is True)
    require(doc["job"]==spec["label"] and doc["sizes"]==sizes and
            doc["meta"]["receipt"]==review["jobs"][doc["job"]]["receipt"])
    require(0<doc["meta"]["peak_kib"]<=spec["mem_gib"]*1024**2 and
            0<=doc["meta"]["cpu_seconds"]<960 and re.fullmatch(d.HEX,doc["meta"]["sha256"]))
    doc.update(stage=stage,record=digest((HERE/"records"/(stage+".json")).read_bytes()),fixed=fixed)
    p=HERE/"proofs"/(stage+".json")
    if p.exists():
        require(d.read(p)==doc)
    else:
        require(not publish)
        p.parent.mkdir(exist_ok=True)
        d.write(p,doc)
    if publish:
        require(digest(raw.encode("ascii"))==expected)
    else:
        require(raw is None)
    return raw


if __name__ == "__main__":
    try:
        action, step = sys.argv[1:]
        require(re.fullmatch("[a-z][a-z0-9_]{0,30}", step))
        if action == "live":
            verify(step)
        else:
            require(action == "offline")
            offline(step)
        print("VERIFIED", step)
    except BaseException:
        sys.exit("SO3-DIPOLE REVIEW BLOCKED")
