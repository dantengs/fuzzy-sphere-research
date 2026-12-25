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
                      require, snapshot, BASE)

from large import command as slurm_reader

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
    assert job["reference"] is (job["entry"] in ("ischeck","reference","total"))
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
        libs=[lib for lib in metrics["blas"] if lib["user_api"]=="blas"]
        assert libs and all(lib["num_threads"]==1 and lib["architecture"]=="Haswell" for lib in libs)
        assert 0 < metrics["peak_kib"] <= job["mem_gib"] * 1024**2
        assert not z.read("worker.log")
        target = job["expect"][0]
        raw = z.read("data/"+target)
        if target=="result.json":
            assert job["expect"]==["result.json","raw.npz"]
            result=json.loads(raw)
            assert result["schema"]=="ising/2" and result["label"]==label
            assert result["case"]==cases["inputs"][label]
            assert result["measurements"]==sha(z.read("data/raw.npz"))
            assert (result["case"]["kind"]!="reference")==bool(result["rows"])
            assert set(result)=={"schema","label","measurements","case","rows"}
            entry=job["entry"]
            assert entry=={"sample":"trial","reference":"reference","sum":"total"}[result["case"]["kind"]]
            files={Path(k).name for k in job["files"]}
            assert files==({"trial.py","measure.py","spectrum.py","cases.json"} if entry=="trial"
                           else {entry+".py","cases.json"})
        else:
            assert job["expect"]==["audit.json"]
            assert {Path(k).name for k in job["files"]}=={"ischeck.py","estimator.py","replay.py","evaluate.py","cases.json"}
    return raw, dict(sha256=sha(raw), receipt=rec["receipt"], runtime=sha(rt),
                     peak_kib=metrics["peak_kib"], cpu_seconds=metrics["user_seconds"]+metrics["system_seconds"])

assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode
import os
assert os.environ["SLURM_CPUS_PER_TASK"]=="1"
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

raw, evidence = {}, {}
for label in primary["jobs"]:
    raw[label], evidence[label] = read_job(primary,label)
check_label, = review["jobs"]
data, evidence[check_label] = read_job(review,check_label)
audit = json.loads(data)
assert audit["schema"] == "ising-audit/2" and audit["verified"] is True
assert audit["inputs"] == {k:sha(b) for k,b in raw.items()}
assert audit["sizes"] == cases["sizes"] and audit["checks"] == checks
assert set(audit) == {"schema","verified","inputs","sizes","checks","measurements","calibration","assessments"}
samples={name:json.loads(b) for name,b in raw.items()}
assert audit["measurements"]=={name:v["measurements"] for name,v in samples.items()}
sizes=cases["sizes"]
assert sizes==[4,5,6,7,8]
assert [a["n"] for a in audit["assessments"]]==sizes
for a in audit["assessments"]:
    n=a["n"]
    for k in ("s","t"):
        assert samples["ib"+k+str(n)]["rows"]==[a["sample" if k=="s" else "total"]]
    assert a["sample"]["n"]==a["total"]["n"]==n
    assert len(a["ed"])==9 and len(a["total"]["values"])==2
    for k,m in [("pool",256),("first",128),("second",128)]:
        record=a["mc"][k]
        assert len(record["deleted"])==m and len(record["value"])==len(record["se"])==18
    rule=a["acceptance"]
    assert set(rule)=={"passed","failures","critical"}
    assert type(rule["critical"]) is float and 0<rule["critical"]<10
    flags=rule["failures"]
    assert type(flags) is list and all(type(v) is str and v and "|" not in v for v in flags)
    assert len(set(flags))==len(flags) and rule["passed"] is (not flags)
converted = json.dumps(audit["assessments"],allow_nan=False,sort_keys=True,separators=(",",":")).encode("ascii")
assert sha(converted)==audit["calibration"]
report = dict(jobs=evidence,verified=True,calibration=audit["calibration"])
raw[check_label] = data
if publish:
    assert all(evidence[k]["sha256"] == wanted[k] for k in wanted)
    report["data"] = {k:raw[k].decode("ascii") for k in wanted}
print(json.dumps(report, sort_keys=True))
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
    for label, job in rec["jobs"].items():
        task = manifest["jobs"][label]
        require(task["nodes"] is None)
        require(job["state"] == "COMPLETED" and job["exit_code"] == "0:0")
        require(job["partition"] == "normal" and job["cpus_per_task"] == "1")
    return rec, fixed


def verify(stage, publish=False):
    spec = d.read(HERE / "plan.json")
    settings = spec["stages"][stage]
    primary, locked = offline(settings["source"])
    review, fixed = offline(stage)
    require(locked == fixed and len(settings["jobs"]) == 1)
    job, = settings["jobs"].values()
    ids = [job["id"] for rec in (primary, review) for job in rec["jobs"].values()]
    require(len(ids) == len(set(ids)))
    proof_path = HERE / "proofs" / (stage+".json")
    wanted = {}
    if publish:
        # Release only the requested Ising benchmark, after
        # every pre-registered batch has separate approval and a current proof.
        for tag,group in spec["stages"].items():
            if "source" not in group:
                continue
            audit = HERE/"proofs"/(tag+".json")
            done = HERE/"reviews"/(tag+".json")
            notes = done.with_suffix(".md")
            for path in (audit,done,notes):
                require(path.read_bytes()==git("cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix()))
            accepted = d.read(done)
            require(set(accepted)=={"stage","cleared","proof","review_sha256"})
            require(accepted["stage"]==tag and accepted["cleared"] is True and
                    accepted["proof"]==digest(audit.read_bytes()) and
                    accepted["review_sha256"]==digest(notes.read_bytes()) and
                    d.read(audit)["verified"] is True)
            if tag!=stage:
                verify(tag)
        require(proof_path.read_bytes() == git("cat-file","blob","HEAD:"+PREFIX+"proofs/"+stage+".json"))
        prior = d.read(proof_path)
        gate = HERE/"reviews"/(stage+".json")
        review_text = gate.with_suffix(".md")
        for path in (gate,review_text):
            require(path.read_bytes() == git("cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix()))
        approval = d.read(gate)
        require(approval["stage"]==stage and approval["cleared"] is True and
                approval["proof"]==digest(proof_path.read_bytes()) and
                approval["review_sha256"]==digest(review_text.read_bytes()))
        extra=HERE/"proofs"/("penalty_"+stage+".json")
        require(extra.read_bytes()==git("cat-file","blob","HEAD:"+extra.relative_to(ROOT).as_posix()))
        meta=d.read(extra)
        require(meta["stage"]==stage and meta["verified"] is True and meta["reader"].isdigit())
        require(digest(extra.read_bytes()).encode("ascii") in review_text.read_bytes())
        require(meta["sources"]=={q.relative_to(ROOT).as_posix():digest(q.read_bytes())
                                    for q in (proof_path,HERE/"proof.py",HERE/"penalty.py")})
        require(re.fullmatch(d.HEX,meta["payload"]))
        from penalty import PROBE
        require(Path(sys.modules["penalty"].__file__).resolve()==HERE/"penalty.py")
        pinmap=dict(primary=primary,review=review,pins=prior["jobs"])
        payload=("".join(k+"="+repr(v)+"\n" for k,v in pinmap.items())+
                 REMOTE.split("raw, evidence = {}, {}")[0]+PROBE).encode()
        require(digest(payload)==meta["payload"])
        key, = settings["jobs"]
        wanted = {name:v["sha256"] for name,v in prior["jobs"].items()}
        require(set(wanted)==set(primary["jobs"])|{key})
        require(wanted)
    args = dict(primary=primary, review=review, cases=job["cases"],
                checks=job["cases"]["checks"], publish=publish, wanted=wanted)
    command = slurm_reader(PARENT+"/"+stage)
    source = "".join(k+"="+repr(v)+"\n" for k,v in args.items())+REMOTE
    r = subprocess.run(["ssh", *d.SSH, d.TARGET, command], cwd=ROOT, input=source.encode(),
                       capture_output=True, check=True)
    report = json.loads(r.stdout)
    data = report.pop("data", {})
    require(set(report) == {"verified","jobs","calibration"} and report["verified"] is True)
    require(re.fullmatch(d.HEX,report["calibration"]))
    require(set(report["jobs"]) == set(primary["jobs"]) | set(review["jobs"]))
    for name, record in {**primary["jobs"], **review["jobs"]}.items():
        proof = report["jobs"][name]
        require(set(proof) == {"sha256","receipt","runtime","peak_kib","cpu_seconds"})
        require(all(re.fullmatch(d.HEX, proof[t]) for t in ("sha256","receipt","runtime")))
        require(proof["receipt"] == record["receipt"] and 0 < proof["peak_kib"] <= 92*1024**2)
        require(0 <= proof["cpu_seconds"] < 28860)
    report.update(stage=stage, sources=fixed, records={
        rec["stage"]:digest((HERE/"records"/(rec["stage"]+".json")).read_bytes())
        for rec in (primary, review)})
    if proof_path.exists():
        require(d.read(proof_path) == report)
    else:
        require(not publish)
        proof_path.parent.mkdir(exist_ok=True)
        d.write(proof_path, report)
    require(set(data) == set(wanted))
    for k, s in data.items():
        require(digest(s.encode("ascii")) == wanted[k])
    return data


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
        sys.exit("SO3-ISING REVIEW BLOCKED")
