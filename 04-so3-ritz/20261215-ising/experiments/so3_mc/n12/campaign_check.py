"""Retain the authenticated nonphysical canaries and the exact scoped directory scan."""
import hashlib
import json
from pathlib import Path
import re
import struct
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import dispatch as d
import inventory

CANARY = r"""
import ast, io, json, pathlib, struct, sys, zipfile
from hashlib import sha256

def h(data):
    return sha256(data).hexdigest()

assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
root = pathlib.Path.cwd()
assert root.resolve() == pathlib.Path(rec["directory"]) and root.name in {"probe1","probe2"}
manifest = (root/"manifest.json").read_bytes()
assert h(manifest) == rec["manifest"]
doc = json.loads(manifest)
assert doc["commit"] == rec["commit"] and doc["stage"] == root.name
assert set(doc["jobs"]) == set(rec["jobs"]) == {"fixture"}
for p, pin in doc["supervisor"].items():
    assert h((root/p).read_bytes()) == pin
sys.path.insert(0, str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(rec["manifest"]) == doc
label = "fixture"
job, info = doc["jobs"][label], rec["jobs"][label]
folder = engine.STORE/label
assert not job["inputs"] and not job["reference"] and job["entry"] == "canary"
assert info["state"] == "COMPLETED" and info["exit_code"] == "0:0"
assert engine.freeze(doc, rec["manifest"],label) == (folder/"freeze.json").read_bytes()
archive = engine.payload(folder,info["receipt"],info["freeze"])
with zipfile.ZipFile(io.BytesIO(archive)) as z:
    assert sorted(z.namelist()) == ["data/audit.json","data/raw.npz","runtime.json","worker.log"]
    run, audit, npz = (z.read(n) for n in ("runtime.json","data/audit.json","data/raw.npz"))
rt = json.loads(run)
task = engine.encode(dict(label=label, entry="canary", reference=job["reference"],
                          interface=job["interface"], sources=[]))
assert rt["task"] == h(task) and rt["freeze"] == info["freeze"]
assert rt["job"] == str(info["id"]) and rt["returncode"] == 0
assert rt["threads"] == 1 and rt["node"].split(".")[0] == info["node"]
fields = dict(type="fixture",isolated=True,tamper_rejected=True,
              numba="0.60.0",numpy="2.0.2",scipy="1.13.1")
if root.name == "probe2":
    fields["mac_checked"] = True
assert json.dumps(json.loads(audit),sort_keys=True) == json.dumps(fields,sort_keys=True)
with zipfile.ZipFile(io.BytesIO(npz)) as z:
    assert z.namelist() == ["values.npy"]
    npy = z.read("values.npy")
assert npy[:8] == b"\x93NUMPY\x01\x00"
i = 10 + int.from_bytes(npy[8:10],"little")
assert ast.literal_eval(npy[10:i].decode("ascii")) == dict(descr="<f8",fortran_order=False,shape=(4,5))
assert npy[i:] == struct.pack("<20d", *range(20))
print(json.dumps(dict(receipt=info["receipt"],runtime=h(run),audit=h(audit),
                      raw=h(npz),npy=h(npy),values=h(npy[i:]))))
"""


def canary(stage):
    rec = d.read(HERE/"records"/(stage+".json"))
    base = d.PARENT+"/"+stage
    d.require(stage in ("probe1","probe2") and base == rec["directory"])
    cmd = ("set -eu; umask 077; cd "+base+
           "; ulimit -c 0; ulimit -v 524288; timeout 30s nice -n 19 /usr/bin/python3 -I -B -S -")
    worker = "rec="+repr(rec)+"\n"+CANARY
    p = subprocess.run(["ssh", *d.SSH, d.TARGET, cmd], capture_output=True, check=True,
                       input=worker.encode(), cwd=d.ROOT, timeout=50)
    proof = json.loads(p.stdout)
    d.require(set(proof) == {"receipt","runtime","raw","audit","values","npy"})
    d.require(all(re.fullmatch(d.HEX,v) for v in proof.values()))
    d.require(proof["receipt"] == rec["jobs"]["fixture"]["receipt"])
    d.require(proof["values"] == d.sha(b"".join(struct.pack("<d",float(x)) for x in range(20))))
    return proof


def check():
    census, scan = inventory.check(snapshot=True)
    d.require(census == d.read(HERE/"inventory.json"))
    d.require(census["stages"] == 21 and census["jobs"] == 65)
    evidence = {s:canary(s) for s in ("probe1","probe2")}
    d.require(evidence["probe1"]["npy"] == evidence["probe2"]["npy"])
    pins = {k:hashlib.sha256((HERE/k).read_bytes()).hexdigest()
            for k in ("campaign_check.py","inventory.py","inventory.json","resources.py",
                      "resources.json","dispatch.py","local_audit.json","proof_chain.json",
                      "control_proofs.json")}
    return dict(pins=pins, scan=scan, canaries=evidence, scope=census["scope"])


if __name__ == "__main__":
    try:
        result = check()
        path = HERE/"campaign_check.json"
        if path.exists():
            d.require(d.read(path) == result)
        else:
            d.write(path,result)
    except BaseException:
        sys.exit("SUPPLEMENTARY PROOF BLOCKED")
    print("SCOPED CENSUS AND BOTH CANARIES VERIFIED")
