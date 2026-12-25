"""Read only authenticated technical evidence for paired deterministic jobs."""
from pathlib import Path
import json
import re
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from first.bundle import configure, d, git, GROUPS, NEW, WORK, link, require
configure()

CHECKS = sorted((
    "angular_integrals",
    "archive_schema",
    "car_sparse_layers",
    "compensated_all_right_peers",
    "digest_binding",
    "insertion_identity",
    "integer_packing",
    "ordered_analytic_roots",
    "projected_seed_norms",
    "rank_policy",
    "same_depth_offsets",
    "sector_charges",
    "signed_absolute_rows",
    "signed_fsum",
    "stratum_partition",
    "summary_schema",
))

REMOTE = r"""
import io, json, sys, zipfile
from pathlib import Path
from hashlib import sha256

def h(data):
    return sha256(data).hexdigest()

def pairs(seq):
    obj = dict(seq)
    assert len(obj) == len(seq)
    return obj

def parse(b):
    return json.loads(b,object_pairs_hook=pairs)

def open_job(rec, label):
    base = Path(rec["directory"])
    assert base.resolve() == base and base.name == rec["stage"]
    manifest = (base/"manifest.json").read_bytes()
    assert h(manifest) == rec["manifest"]
    doc = parse(manifest)
    assert doc["commit"] == rec["commit"] and doc["stage"] == rec["stage"]
    for p,pin in doc["supervisor"].items():
        assert h((base/p).read_bytes()) == pin
    task = doc["jobs"][label]
    r = rec["jobs"][label]
    assert not task["reference"] and r["state"] == "COMPLETED" and r["exit_code"] == "0:0"
    folder = base/"scratch"/"so3_blind"/label
    assert engine.freeze(doc,rec["manifest"],label) == (folder/"freeze.json").read_bytes()
    assert not list(folder.glob(".private-*"))
    raw = engine.payload(folder,r["receipt"],r["freeze"])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        engine.validate_outputs(z,task["expect"],str(r["id"]),r["node"],r["freeze"],
                                h(engine.task_bytes(label,task)))
        rt = z.read("runtime.json")
        m = parse(rt)["metrics"]
        assert m["numba_threads"] == 1 and 0 < m["peak_kib"] <= task["mem_gib"]*1024**2
        assert all(x["num_threads"] == 1 for x in m["blas"] if x["user_api"]=="blas")
        evidence = dict(receipt=r["receipt"],runtime=h(rt),peak_kib=m["peak_kib"])
        files = {k:z.read("data/"+k) for k in task["expect"]}
        return files,evidence

assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
base = Path.cwd()
assert base.resolve() == Path(secondary["directory"])
manifest = (base/"manifest.json").read_bytes()
assert h(manifest) == secondary["manifest"]
doc = parse(manifest)
for p,pin in doc["supervisor"].items():
    assert h((base/p).read_bytes()) == pin
sys.path.insert(0,str(base/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(secondary["manifest"]) == doc
out = {}
for label in primary["jobs"]:
    source, producer = open_job(primary,label)
    review, verifier = open_job(secondary,label)
    assert set(source) == {"raw.npz","summary.json"} and set(review) == {"audit.json"}
    summary = parse(source["summary.json"])
    a = parse(review["audit.json"])
    assert set(a) == {"schema","label","n","verified","raw_sha256","summary_sha256","rows","checks"}
    assert a["schema"] == "so3-first-audit/1" and a["verified"] is True
    assert a["checks"] == checks and set(a["rows"]) == {"f","j"}
    assert all(type(r) is int and r > 0 for r in a["rows"].values())
    assert summary["schema"] == "so3-first/1" and summary["g"] == 1
    assert label == a["label"] == summary["label"] == "first"+str(a["n"])
    assert a["n"] == summary["n"] and a["summary_sha256"] == h(source["summary.json"])
    assert a["raw_sha256"] == h(source["raw.npz"]) == summary["raw_sha256"]
    with zipfile.ZipFile(io.BytesIO(source["raw.npz"])) as z:
        assert sorted(z.namelist()) == sorted(f+k+".npy" for f in "fj" for k in ("rows","keys","peers","sizes"))
        arrays = {n:h(z.read(n)) for n in z.namelist()}
    out[label] = dict(source=producer,review=verifier,raw=a["raw_sha256"],summary=a["summary_sha256"],
                      audit=h(review["audit.json"]),arrays=arrays)
print(json.dumps(out,sort_keys=True))
"""


def check(size):
    name = "first_"+size
    stages = (name+"1",name+"_review1")
    labels = set(GROUPS[stages[0]][0])
    sources = {}
    records = []
    for index,stage in enumerate(stages):
        rec = d.read(HERE/"records"/(stage+".json"))
        require(rec["directory"] == d.PARENT+"/"+stage and rec["stage"] == stage)
        base = d.SCRATCH/stage
        require(d.sha((base/"input.tar").read_bytes()) == rec["source_tar"])
        require(d.sha((base/"sealed.tar").read_bytes()) == rec["archive"])
        manifest = d.read(base/"manifest.json")
        d.check_tar(base/"sealed.tar",rec,manifest)
        require(set(rec["jobs"]) == set(manifest["jobs"]) == labels)
        require(manifest["commit"] == rec["commit"])
        for key,h in manifest["git"].items():
            require(d.sha(git("cat-file","blob",rec["commit"]+":"+key)) == h)
            if key in (NEW+"direct.py", NEW+"direct.json", WORK+"states.py",
                       NEW+"first/first_sum.py",NEW+"first/first_verify.py",NEW+"first/protocol.md"):
                require(d.sha((d.ROOT/key).read_bytes()) == h)
                require(sources.setdefault(key,h) == h)
        for label,task in manifest["jobs"].items():
            require(task["entry"] == ("first_sum","first_verify")[index] and not task["reference"])
            if index:
                require(set(task["files"]) == {NEW+"direct.json",NEW+"first_verify.py"})
            require(task["inputs"] == ({label:link(records[0],label)} if index else {}))
            require(task["files"][NEW+task["entry"]+".py"] == sources[NEW+"first/"+task["entry"]+".py"])
        records.append(rec)
    require(len(sources)==6 and len({j["id"] for r in records for j in r["jobs"].values()}) == 2*len(labels))
    args = dict(primary=records[0],secondary=records[1],checks=CHECKS)
    remote = "".join(k+"="+repr(v)+"\n" for k,v in args.items())+REMOTE
    cmd = ("set -eu; umask 077; cd "+records[1]["directory"]+
           "; ulimit -c 0; ulimit -v 1572864; timeout 45s nice -n 19 /usr/bin/python3 -B -I -S -")
    result = subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],input=remote.encode(),capture_output=True,
                            check=True,timeout=60,cwd=d.ROOT)
    pairs = json.loads(result.stdout)
    require(set(pairs) == labels)
    for label,p in pairs.items():
        require(set(p) == {"source","review","raw","summary","audit","arrays"})
        require(set(p["arrays"]) == {f+k+".npy" for f in "fj" for k in ("rows","keys","peers","sizes")})
        require(all(re.fullmatch(d.HEX,h) for h in [p["raw"],p["summary"],p["audit"],*p["arrays"].values()]))
        for k,r in zip(("source","review"),records):
            e = p[k]
            require(set(e)=={"receipt","runtime","peak_kib"} and e["receipt"] == r["jobs"][label]["receipt"])
            require(re.fullmatch(d.HEX,e["runtime"]) and type(e["peak_kib"]) is int and 0<e["peak_kib"]<=6*1024**2)
    return dict(verified=True,pairs=pairs,checks=CHECKS,numerical_sources=sources,
                verifier=d.sha(Path(__file__).read_bytes()),
                records={s:d.sha((HERE/"records"/(s+".json")).read_bytes()) for s in stages})


if __name__ == "__main__":
    try:
        size, = sys.argv[1:]
        require(size in ("small","large"))
        out = check(size)
        path = HERE/"proofs"/(size+".json")
        path.parent.mkdir(exist_ok=True)
        if path.exists():
            require(d.read(path) == out)
        else:
            d.write(path,out)
    except BaseException:
        sys.exit("FIRST-LAYER REVIEW BLOCKED")
    print("FIRST-LAYER EVIDENCE VERIFIED")
