"""Record only cryptographic links and verification coverage, never physics flags."""
import json
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dispatch as d


REMOTE = r"""
import io,json,sys,zipfile
from pathlib import Path
from hashlib import sha256

def sha(data):
    return sha256(data).hexdigest()

def unique(items):
    result = dict(items)
    assert len(result) == len(items)
    return result

root = Path.cwd()
assert __debug__ and sys.flags.isolated and sys.flags.no_site
assert root.resolve() == Path(rec["directory"]) and root.name == rec["stage"]
manifest = (root/"manifest.json").read_bytes()
assert sha(manifest) == rec["manifest"]
doc = json.loads(manifest,object_pairs_hook=unique)
assert doc["commit"] == rec["commit"] and set(doc["jobs"]) == set(rec["jobs"])
for p,h in doc["supervisor"].items():
    assert sha((root/p).read_bytes()) == h
sys.path.insert(0, str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(rec["manifest"]) == doc

output = {}
for k, task in doc["jobs"].items():
    item = rec["jobs"][k]
    folder = engine.STORE/k
    assert item["state"] == "COMPLETED" and item["exit_code"] == "0:0"
    assert engine.freeze(doc,rec["manifest"],k) == (folder/"freeze.json").read_bytes()
    assert task["entry"] == family + ("","_verify","_join")[stage]
    raw = engine.payload(folder,item["receipt"],item["freeze"])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        runtime = json.loads(z.read("runtime.json"), object_pairs_hook=unique)
        assert runtime["job"] == str(item["id"]) and runtime["returncode"] == 0
        assert runtime["node"].split(".")[0] == item["node"] and runtime["threads"] == 1
        assert runtime["freeze"] == item["freeze"] and runtime["task"] == sha(engine.task_bytes(k,task))
        hashes = {"receipt":item["receipt"]}
        if stage == 0:
            assert task["inputs"] == {} and not task["reference"]
            hashes["raw"] = sha(z.read("data/raw.npz"))
            hashes["summary"] = sha(z.read("data/summary.json"))
        elif stage == 1:
            parent = task["inputs"][k]
            prior = sources[k]
            assert parent["receipt"] == prior["receipt"] and parent["node"] == item["node"]
            assert parent["label"] == k and parent["slurm"] != runtime["job"]
            b = z.read("data/audit.json")
            a = json.loads(b,object_pairs_hook=unique)
            assert a["label"] == k and a["raw_sha256"] == prior["raw"]
            assert a["summary_sha256"] == prior["summary"]
            if family == "af":
                assert a["ok"] is True and a["phase"] == "complete"
                assert a["replayed_groups"] == len(a["groups"]) == 64
                for i, g in enumerate(a["groups"]):
                    assert i == g["group"] and g["bounds_verified"] and g["byte_replay_verified"]
                    assert all(g[n+"_sha256"] == g["replay_"+n+"_sha256"] for n in ("data","diag"))
            else:
                engine.direct_pair(task,k,item["node"],str(item["id"]),a)
                assert a["core_replayed"] == {"f":1,"j":24} and len(a["array_sha256"]) == 16
                assert len(a["checks"]) == 8 and all(v is True for v in a["checks"].values())
                assert len({tuple(key) for seq in a["seeds"].values() for key in seq}) == 256
            hashes["proof"] = sha(b)
        else:
            assert k == family+"join"
            b = z.read("data/audit.json")
            a = json.loads(b,object_pairs_hook=unique)
            assert a["verified"] is True and set(a["streams"]) == set(sources) == set(proofs)
            hashes["aggregate"] = sha(z.read("data/"+family+".json"))
            assert a["sha256"] == hashes["aggregate"]
            assert len(task["inputs"]) == 2*len(sources)
            for label, info in a["streams"].items():
                assert task["inputs"][label]["receipt"] == sources[label]["receipt"]
                assert task["inputs"]["proof_"+label]["receipt"] == proofs[label]["receipt"]
                assert info["groups"] == 64 and info["proof"] == proofs[label]["proof"]
                assert all(info[f] == sources[label][f] for f in ("raw","summary"))
            if family == "direct":
                assert a["phase"] == "COMPLETE" and a["certifies_physical_spectrum"] is False
                assert len(a["checks"]) == 9 and all(v is True for v in a["checks"].values())
            hashes["join_proof"] = sha(b)
    del raw
    output[k] = hashes
print(json.dumps(output))
"""


def check(family, stage, sources=None, proofs=None):
    name = family + ("1","_review1","_join1")[stage]
    record = d.read(HERE/"records"/(name+".json"))
    base = d.PARENT+"/"+name
    d.require(base == record["directory"] and name == record["stage"])
    cmd = ("set -eu; umask 077; cd "+base+
           "; ulimit -c 0; ulimit -v 1572864; timeout 45s nice -n 19 /usr/bin/python3 -I -B -S -")
    args = dict(family=family,stage=stage,rec=record,sources=sources,proofs=proofs)
    script = "".join(k+"="+repr(v)+"\n" for k,v in args.items())+REMOTE
    proc = subprocess.run(["ssh", *d.SSH, d.TARGET, cmd], cwd=d.ROOT,
                          capture_output=True, input=script.encode(), timeout=60, check=True)
    output = json.loads(proc.stdout)
    d.require(set(output) == set(record["jobs"]))
    for k, fields in output.items():
        d.require(set(fields) == ({"receipt","raw","summary"},{"receipt","proof"},
                                  {"receipt","aggregate","join_proof"})[stage])
        d.require(all(re.fullmatch(d.HEX,h) for h in fields.values()))
        d.require(fields["receipt"] == record["jobs"][k]["receipt"])
    return output


if __name__ == "__main__":
    try:
        d.require(sys.flags.isolated and __debug__)
        result = dict(script=sha256(Path(__file__).read_bytes()).hexdigest())
        for family in ("af","direct"):
            origin = check(family,0)
            proofs = check(family,1,origin)
            joined = check(family,2,origin,proofs)
            result[family] = dict(origin=origin,reviews=proofs,terminal=joined,verified=True)
        target = HERE/"proof_chain.json"
        if target.exists():
            d.require(d.read(target) == result)
        else:
            d.write(target,result)
    except BaseException:
        sys.exit("PROOF CHAIN BLOCKED")
    print("BOTH TERMINAL PROOF CHAINS MATCH")
