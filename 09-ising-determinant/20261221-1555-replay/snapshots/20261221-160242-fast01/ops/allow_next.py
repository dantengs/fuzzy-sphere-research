"""N=6 replay only after every N=5 offline identity check; never read an ED file."""
from pathlib import Path
import hashlib
import json
import os
import re
import sys

prefix = sys.argv[1]
def require(ok):
    if not ok:
        raise RuntimeError("replay not qualified")
require(re.fullmatch(r"[a-z0-9_]*5",prefix))
def directory(tag):
    return Path("jobs",prefix+tag)
def load(file):
    return json.loads(file.read_bytes())

seals=[Path("locks",prefix+".plan")]
stages=["fbench","fsmall","freplay","fverify"]
version=None
for tag in stages:
    root=directory(tag)
    v,c,n,role=(root/"config").read_text().split()
    if version is None:
        version=v
    require((v,n,role)==(version,"5",tag))
    require((root/"phase").read_text().strip()=="sealed")
    seals.append(root/"seal")
bench=directory("fbench")
for member in (bench/"layout").read_text().strip().split(","):
    host = member.split(":")[0]
    fp=bench/"run"/("synthetic."+host)/"bench.json"
    doc=load(fp)
    require(doc["pass"] is True and doc["synthetic"]["pass"] is True and doc["speedup"]>1.05)
    seals.append(fp)
audit=directory("fsmall")/"run"/"audit.json"
doc=load(audit)
require(doc["N"]==5 and doc["edge_id"]==173 and doc["pass"] is True)
verified=directory("fverify")/"run"/"verification.json"
doc=load(verified)
require(doc["N"]==5 and doc["passed"] is True and not doc["failed_fields"])
require(doc["path_bytes_identical"]==32768*16*5*5*16)
require(doc["comparisons"]["raw.bin"]["entries"]==2016*8*2*8)
require(all(t["passed"] for t in doc["comparisons"].values()))
seals.extend([audit,verified])
tmp=Path("locks",prefix+".permit")
with tmp.open("x") as f:
    for p in seals:
        print(hashlib.sha256(p.read_bytes()).hexdigest(),p,sep="  ",file=f)
    f.flush()
    os.fsync(f.fileno())
tmp.chmod(0o400)
os.link(tmp,"locks/fast6")
