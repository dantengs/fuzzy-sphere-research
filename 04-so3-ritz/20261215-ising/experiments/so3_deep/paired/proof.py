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
    assert job["reference"] is (job["entry"]=="paired_audit" or label[2] in ("e","r"))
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
            assert job["expect"]==["result.json","raw.npz"]
            result=json.loads(raw)
            assert result["schema"]=="so3-paired/1" and result["label"]==label
            assert result["case"]==cases["inputs"][label]
            assert result["measurements"]==sha(z.read("data/raw.npz"))
            assert (result["case"]["kind"]=="sample")==bool(result["rows"])
            files = {Path(k).name:v for k,v in job["files"].items()}
            names = set(files)-{"paired_worker.py","cases.json"}
            assert result["meta"]=={k:files[k] for k in names}
        else:
            assert job["expect"]==["audit.json"]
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
assert audit["schema"] == "so3-paired-audit/1" and audit["verified"] is True
assert audit["inputs"] == {k:sha(b) for k,b in raw.items()}
assert audit["sizes"] == cases["sizes"] and audit["checks"] == checks
assert set(audit) == {"schema","verified","inputs","sizes","checks","measurements","calibration","assessments"}
samples={name:json.loads(b) for name,b in raw.items()}
assert audit["measurements"]=={name:v["measurements"] for name,v in samples.items()}
sizes=cases["sizes"]
assert sizes==sorted(set(sizes)) and (max(sizes)<=6 or min(sizes)>6)
assert ("explicit" in checks)==(max(sizes)<=6)
assert [a["n"] for a in audit["assessments"]]==sizes
for a in audit["assessments"]:
    n=a["n"]
    candidate,=[r for v in samples.values() for r in v["rows"] if r["n"]==n]
    assert a["report_sha256"]==sha(json.dumps(candidate,allow_nan=False,sort_keys=True,
                                            separators=(",",":")).encode("ascii"))
    assert 3<=n<=12 and len(candidate["rows"])==48 and len(candidate["replicates"])==2
    c=a["counts"]
    assert c["sectors"]==2 and c["rows"]==50 and c["deletions"]==6272
    assert c["sector_solves"]==c["reverse_solves"]==12644 and candidate["checked_solves"]==dict(S=12644,J=12644)
    assert c["canonical_ensembles"]==6322 and c["control_sectors"]==48
    assert c["reference_patterns"]>0 and c["explicit_patterns"]==(c["reference_patterns"] if n<=6 else 0)
    assert c["paired_groups"]==128 and c["sector_blocks"]==256 and 1<=c["strata"]<=3
    assert c["draw_ids"]==65536*c["strata"] and c["sector_layers"]==256*c["strata"]
    assert [(r["depth"],r["cut"]) for r in a["population"]]==[
        (d,cut) for cut in (1.e-8,1.e-7,1.e-9) for d in range(1,9)]
    assert all(set(r["channels"])=={"S","J"} for r in a["population"])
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
        # Release only the requested paired statistics, after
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
        sys.exit("SO3-PAIRED REVIEW BLOCKED")
