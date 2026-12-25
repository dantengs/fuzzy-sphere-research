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
                      require, snapshot, BASE, link as d_link)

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
    assert not job["reference"] and rec["state"]=="COMPLETED" and rec["exit_code"]=="0:0"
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
            assert job["expect"]==["result.json"]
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

raw, evidence = {}, {}
for label in primary["jobs"]:
    raw[label], evidence[label] = read_job(primary,label)
label0, = gate_record["jobs"]
body, evidence[label0] = read_job(gate_record,label0)
assert json.loads(body)==dict(schema="so3-matrices/1",sizes=cases["sizes"],verified=True,
                               inputs={k:sha(b) for k,b in raw.items()})
check_label, = review["jobs"]
data, evidence[check_label] = read_job(review,check_label)
audit = json.loads(data)
assert audit["schema"] == "so3-norm-audit/1" and audit["verified"] is True
assert not set(legacy).intersection(raw)
assert audit["inputs"] == {**{k:sha(b) for k,b in raw.items()},**legacy}
for k,b in raw.items():
    item = json.loads(b)
    assert item["schema"]=="so3-norm/1" and item["label"]==k and item["case"]==cases["inputs"][k]
    src = ("scalar_norm.cpp" if item["case"]["kind"]=="stream" else "explicit_k.py")
    assert item["meta"]["source"]==locked_sources["experiments/so3_deep/residual/"+src]
    if item["case"]["kind"]=="stream":
        assert item["meta"]["library"]==native["images"]["scalar_norm.so"]
        assert item["meta"]["compiler"]==native["compiler"]["compiler"]
        assert item["meta"]["flags"]==native["compiler"]["flags"]
    for value in item["rows"]:
        row, = [r for r in audit["assessments"] if r["n"]==value["n"]]
        kind = str(item["case"].get("leg","exact"))
        assert row["matrices"][kind]==value and row["metas"][kind]==item["meta"]
assert audit["sizes"] == cases["sizes"] and audit["checks"] == checks
assert [x["n"] for x in audit["assessments"]]==cases["sizes"]
assert set(audit) == {"schema","verified","inputs","sizes","checks","calibration","assessments"}
converted = json.dumps(audit["assessments"],allow_nan=False,sort_keys=True,separators=(",",":")).encode("ascii")
assert sha(converted)==audit["calibration"]
previous = {}
for tag,record in old_records.items():
    old,meta0 = read_job(record,tag)
    assert sha(old)==legacy[tag]
    previous[tag] = json.loads(old)
# RECONSTRUCTION
recheck(audit,previous)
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
    for job in rec["jobs"].values():
        require(job["state"] == "COMPLETED" and job["exit_code"] == "0:0")
        require(job["partition"] == "normal" and job["cpus_per_task"] == "1")
    return rec, fixed


def matrix_gate(stage):
    """Re-authenticate the gate result before the old input is linkable."""
    spec = d.read(HERE/"plan.json")["stages"][stage]
    primary,pins = offline(spec["matrix_source"])
    validation,fixed = offline(stage)
    require(pins==fixed and len(spec["jobs"])==1)
    label, = spec["jobs"]
    cases = spec["jobs"][label]["cases"]
    require(cases["extra"]=={} and set(cases["inputs"])==set(primary["jobs"]))
    meta = d.read(SCRATCH/stage/"manifest.json")
    require(meta["jobs"][label]["inputs"]=={
        k:d_link(primary,k) for k in primary["jobs"]})
    args = dict(review=validation,gate_record=validation,primary=primary,cases=cases)
    code = ("".join(k+"="+repr(v)+"\n" for k,v in args.items())+
            REMOTE.split('check_label, = review["jobs"]')[0]+'print("MATRIX VERIFIED")\n')
    command = ("set -eu; umask 077; cd "+PARENT+"/"+stage+
               "; ulimit -c 0; ulimit -v 1572864; timeout 90s nice -n 19 /usr/bin/python3 -B -I -S -")
    result = subprocess.run(["ssh",*d.SSH,d.TARGET,command],cwd=ROOT,input=code.encode(),
                            timeout=110,capture_output=True,check=True)
    require(result.stdout==b"MATRIX VERIFIED\n")


def verify(stage, publish=False):
    spec = d.read(HERE / "plan.json")
    settings = spec["stages"][stage]
    primary, locked = offline(settings["source"])
    matrix_record, gate_pins = offline(settings["matrix_gate"])
    review, fixed = offline(stage)
    require(locked == gate_pins == fixed and len(settings["jobs"]) == 1)
    job, = settings["jobs"].values()
    ids = [job["id"] for rec in (primary, matrix_record, review) for job in rec["jobs"].values()]
    require(len(ids) == len(set(ids)))
    legacy = {k:d.read(HERE.parent/"proofs"/(v["proof"]+".json"))["jobs"][k]["sha256"]
              for k,v in job["cases"]["extra"].items()}
    proof_path = HERE / "proofs" / (stage+".json")
    wanted = {}
    if publish:
        # Release only the requested new deterministic observables, after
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
        wanted[key] = prior["jobs"][key]["sha256"]
        require(wanted)
    old = {k:d.read(HERE.parent/"records"/(v["group"]+".json")) for k,v in job["cases"]["extra"].items()}
    native = d.read(HERE.parent/"native1.json")
    args = dict(primary=primary,native=native,gate_record=matrix_record,old_records=old, review=review, legacy=legacy, locked_sources=fixed, cases=job["cases"],
                checks=job["cases"]["checks"], publish=publish, wanted=wanted)
    command = ("set -eu; umask 077; cd "+PARENT+"/"+stage+
               "; ulimit -c 0; ulimit -v 1572864; timeout 90s nice -n 19 /usr/bin/python3 -B -I -S -")
    body = (HERE/"reconstruct.py").read_bytes()
    require(digest(body)==fixed[PREFIX+"reconstruct.py"])
    source = "".join(k+"="+repr(v)+"\n" for k,v in args.items())+REMOTE.replace(
        "# RECONSTRUCTION",body.decode("ascii"))
    r = subprocess.run(["ssh", *d.SSH, d.TARGET, command], cwd=ROOT, input=source.encode(),
                       timeout=110, capture_output=True, check=True)
    report = json.loads(r.stdout)
    data = report.pop("data", {})
    require(set(report) == {"verified","jobs","calibration"} and report["verified"] is True)
    require(re.fullmatch(d.HEX,report["calibration"]))
    require(set(report["jobs"]) == set(primary["jobs"]) | set(matrix_record["jobs"]) | set(review["jobs"]))
    for name, record in {**primary["jobs"], **matrix_record["jobs"], **review["jobs"]}.items():
        proof = report["jobs"][name]
        require(set(proof) == {"sha256","receipt","runtime","peak_kib","cpu_seconds"})
        require(all(re.fullmatch(d.HEX, proof[t]) for t in ("sha256","receipt","runtime")))
        require(proof["receipt"] == record["receipt"] and 0 < proof["peak_kib"] <= 12*1024**2)
        require(0 <= proof["cpu_seconds"] < 3800)
    if stage=="rs_check3":
        old_attempt = d.read(HERE/"failures/rs2.json")
        require(report["jobs"]["rse"]["sha256"]==old_attempt["summary"]["rse"]["output"])
        require(digest((SCRATCH/"rs2/attempt.tar").read_bytes())==old_attempt["archive"])
    report.update(stage=stage, sources=fixed, records={
        rec["stage"]:digest((HERE/"records"/(rec["stage"]+".json")).read_bytes())
        for rec in (primary, matrix_record, review)})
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
        if action == "matrix":
            matrix_gate(step)
        elif action == "live":
            verify(step)
        else:
            require(action == "offline")
            offline(step)
        print("VERIFIED", step)
    except BaseException:
        sys.exit("SO3-NORM REVIEW BLOCKED")
