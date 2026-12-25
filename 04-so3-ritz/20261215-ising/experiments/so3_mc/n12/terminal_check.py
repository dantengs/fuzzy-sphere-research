"""Authenticated, read-only review of an already joined pilot. No solver imports.

Only the verification commitment can leave the remote process. The review reads
a copy of each summary and verification proof from the original sealed receipt,
before comparing it with the copies carried inside the sealed join evidence.
"""
from pathlib import Path
import json
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import dispatch as d


REMOTE = r"""
import io
import json
from pathlib import Path
import sys
import zipfile
from hashlib import sha256

def uniq(items):
    r = dict(items)
    assert len(r) == len(items)
    return r

def digest(b):
    return sha256(b).hexdigest()

def parse(b):
    return json.loads(b,object_pairs_hook=uniq)

def canonical(doc):
    return json.dumps(doc,sort_keys=True,allow_nan=False).encode()

def package(stage, label, entry):
    rec = records[stage]
    base = root.parent/stage
    assert base.resolve() == Path(rec["directory"]) and base.name == rec["stage"]
    m = (base/"manifest.json").read_bytes()
    assert digest(m) == rec["manifest"]
    doc = parse(m)
    assert doc["stage"] == stage and rec["commit"] == doc["commit"]
    assert set(doc["jobs"]) == set(rec["jobs"])
    for p,h in doc["supervisor"].items():
        assert digest((base/p).read_bytes()) == h
    job = doc["jobs"][label]
    info = rec["jobs"][label]
    assert job["entry"] == entry and not job["reference"]
    assert info["state"] == "COMPLETED" and info["exit_code"] == "0:0"
    folder = base/"scratch"/"so3_blind"/label
    assert not list(folder.glob(".private-*"))
    lock = (folder/"freeze.json").read_bytes()
    assert digest(lock) == info["freeze"]
    frozen = parse(lock)
    assert frozen["manifest"] == rec["manifest"] and frozen["commit"] == rec["commit"]
    assert frozen["job"] == job and frozen["stage"] == stage and frozen["label"] == label
    data = engine.payload(folder, info["receipt"], info["freeze"])
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        engine.validate_outputs(z,job["expect"],str(info["id"]),info["node"],info["freeze"],
                                digest(engine.task_bytes(label,job)))
        names = {"direct":("summary.json","raw.npz"), "direct_verify":("audit.json",),
                 "direct_join":("direct.json","audit.json")}[entry]
        assert set(job["expect"]) == set(names)
        out = {n:z.read("data/"+n) for n in names}
    return job,info,out

assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
root = Path.cwd()
record = records["direct_join1"]
assert root.resolve() == Path(record["directory"])
m = (root/"manifest.json").read_bytes()
assert digest(m) == record["manifest"]
doc = parse(m)
for p,h in doc["supervisor"].items():
    assert digest((root/p).read_bytes()) == h
sys.path.insert(0,str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(record["manifest"]) == doc
job,info,joined = package("direct_join1","directjoin","direct_join")
engine.direct_links(job, "directjoin")
end = chain["terminal"]["directjoin"]
assert digest(joined["audit.json"]) == end["join_proof"]
assert digest(joined["direct.json"]) == end["aggregate"]
assert info["receipt"] == end["receipt"]
audit = parse(joined["audit.json"])
comparison = parse(joined["direct.json"])
assert audit["sha256"] == end["aggregate"] and audit["verified"] is True
assert set(audit["streams"]) == set(chain["origin"]) == set(chain["reviews"]) == {"dmain","drep"}
for label in ("dmain","drep"):
    rec = audit["streams"][label]
    task,r,orig = package("direct1",label,"direct")
    verifier,v,rev = package("direct_review1",label,"direct_verify")
    assert not task["inputs"]
    assert r["receipt"] == job["inputs"][label]["receipt"] == chain["origin"][label]["receipt"]
    assert v["receipt"] == job["inputs"]["proof_"+label]["receipt"] == chain["reviews"][label]["receipt"]
    assert r["node"] == v["node"] and r["id"] != v["id"]
    assert digest(orig["raw.npz"]) == rec["raw"] == chain["origin"][label]["raw"]
    assert digest(orig["summary.json"]) == rec["summary"] == chain["origin"][label]["summary"]
    assert digest(rev["audit.json"]) == rec["proof"] == chain["reviews"][label]["proof"]
    source = parse(orig["summary.json"])
    proof = parse(rev["audit.json"])
    assert canonical(rec["source_summary"]) == canonical(source)
    assert canonical(rec["audit_record"]) == canonical(proof)
    engine.direct_pair(verifier,label,v["node"],str(v["id"]),proof,job["inputs"][label])
    del orig,rev
assert review_terminal(audit,comparison) is True
assert canonical(audit) == canonical(parse(joined["audit.json"]))
assert canonical(comparison) == canonical(parse(joined["direct.json"]))
print(receipt)
"""


def run():
    stages = ("direct1","direct_review1","direct_join1")
    recs = {n:d.read(HERE/"records"/(n+".json")) for n in stages}
    for n,r in recs.items():
        d.require(r["stage"] == n and r["directory"] == d.PARENT+"/"+n)
        d.check_tar(d.SCRATCH/n/"sealed.tar",r,d.read(d.SCRATCH/n/"manifest.json"))
    proof = d.read(HERE/"proof_chain.json")["direct"]
    d.require(proof["verified"] is True)
    guard = (HERE/"terminal_guard.py").read_bytes()
    pins = {}
    for name in ("terminal_guard.py","terminal_check.py","proof_chain.json","dispatch.py",
                 "campaign_check.json",*["records/"+n+".json" for n in stages]):
        p = HERE/name
        file = subprocess.check_output(["git","--no-replace-objects","-C",str(d.ROOT),
                                       "cat-file","blob","HEAD:"+p.relative_to(d.ROOT).as_posix()])
        d.require(file == p.read_bytes())
        pins[name] = d.sha(file)
    d.require(d.sha(guard) == pins["terminal_guard.py"])
    out = dict(scripts_and_inputs=pins, terminal=proof["terminal"]["directjoin"],
               scope="authenticated audit and original summaries, independent final mapping only")
    receipt = d.sha(json.dumps(out,sort_keys=True).encode())
    script = (guard + b"\nreview_terminal = check\n" +
              ("records="+repr(recs)+"\nchain="+repr(proof)+"\nreceipt="+repr(receipt)+"\n"+REMOTE).encode())
    command = ("set -eu; umask 077; cd "+d.PARENT+"/direct_join1"+
               "; ulimit -c 0; ulimit -v 1572864; timeout 45s nice -n 19 /usr/bin/python3 -I -B -S -")
    proc = subprocess.run(["ssh", *d.SSH, d.TARGET, command], cwd=d.ROOT, capture_output=True,
                          input=script, timeout=65, check=True)
    d.require(proc.stdout == (receipt+"\n").encode())
    out.update(verified=True, verification_commitment=receipt)
    return out


if __name__ == "__main__":
    try:
        answer = run()
        path = HERE/"terminal_check.json"
        if path.exists():
            d.require(d.read(path) == answer)
        else:
            d.write(path,answer)
    except BaseException:
        sys.exit("TERMINAL CHECK BLOCKED")
    print("INDEPENDENT TERMINAL CHECK VERIFIED")
