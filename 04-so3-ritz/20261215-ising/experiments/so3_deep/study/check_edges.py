"""Additional read-only check of the *whole* optional dipole multiplet.

The historical label check used min(candidate energies) + tol. Coverage
used max(full cluster energies) + tol. Demand full coverage and reliable
labels to the latter boundary for every reported DIAGNOSTIC, without
altering a solver, a flag or a dimension in any archive.
"""
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile


ROOT = Path(__file__).resolve().parents[3]
BATCH = {"control": ("Control-results.zip", range(3,8)),
         "filtered": ("Filtered-results.zip", range(3,8)),
         "extension": ("Extra-shell.zip", (8,))}
TOL = 1.e-7


def check(obj):
    rows = obj["reference"]["modes"]
    raw = obj["pre_rotation"]
    assert len(raw) == len(rows) and raw == sorted(raw)
    truncated = len(rows) < obj["basis"]
    cid = 0
    for i,r in enumerate(rows):
        cid += int(i > 0 and raw[i]-raw[i-1] > 1.e-8)
        assert r["cluster"] == cid
        assert r["cut"] == (truncated and cid == rows[-1]["cluster"])
    def hits(label):
        return [i for i,r in enumerate(rows) if
                not r["cut"] and max(r["errors"].values()) < TOL and
                all(abs(r["labels"][name]-v) < TOL
                    for name,v in zip(("L2","C2","PH"),label))]
    if obj["dipole"]["status"] != "DIAGNOSTIC":
        assert obj["dipole"]["dimension"] is None
        return 0
    assert obj["verified_low_modes"] is True and obj["dipole"]["replica_covered"] is True
    parent = hits((0,0,1))
    assert len(parent) >= 2
    start = rows[parent[1]]["cluster"]
    nodes = hits((2,0,-1))
    assert nodes == obj["reference"]["indices"]["L1"]
    cid = min(rows[i]["cluster"] for i in nodes if rows[i]["cluster"] > start)
    end = max(r["E"] for r in rows if r["cluster"] == cid) + TOL
    complete = [r for r in rows if r["E"] <= end]
    assert all(not r["cut"] and max(r["errors"].values()) < TOL for r in complete)
    second = [e for e in obj["replica"] if e <= end]
    assert len(second) == len(complete)
    assert len(second) < len(obj["replica"]) or len(second) == obj["basis"]
    for levels in (sorted(r["E"] for r in complete),
                   [x for x in obj["pre_rotation"] if x <= end]):
        assert len(levels) == len(second)
        assert all(abs(a-b) < TOL for a,b in zip(levels,second))
    return 1


def verify(which,ticket):
    filename, ns = BATCH[which]
    assert ticket.startswith(which) and str(int(ticket[len(which):])) == ticket[len(which):]
    rel = "experiments/so3_deep/"+which+"/"+ticket+".json"
    b = (ROOT/rel).read_bytes()
    assert b == subprocess.run(["git","--no-replace-objects","cat-file","blob","HEAD:"+rel],
                               cwd=ROOT,check=True,capture_output=True).stdout
    pin = json.loads(b)
    assert pin["ticket"] == ticket and pin["archive"] == filename
    data = (ROOT/("scratch/so3_"+which)/ticket/filename).read_bytes()
    assert sha256(data).hexdigest() == pin["sha256"]
    objects = []
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        desc = z.read("sources.json")
        assert sha256(desc).hexdigest() == pin["sources"]
        meta = json.loads(desc)
        for group in meta["groups"]:
            name = "raw/"+group["raw"]+".json"
            b = z.read(name)
            assert sha256(b).hexdigest() == meta["files"][name]
            results = json.loads(b)
            assert results["verified"] is True and results["sizes"] == group["sizes"]
            part = results["assessments"]
            assert [r["n"] for r in part] == group["sizes"]
            checksum=sha256(json.dumps(part,allow_nan=False,sort_keys=True,separators=(",",":")).encode())
            assert checksum.hexdigest() == group["calibration"] == results["calibration"]
            objects.extend(part)
    assert [r["n"] for r in objects] == list(ns)
    count = sum(check(a) for a in objects)
    return len(objects),count


if __name__ == "__main__":
    try:
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site and
                sys.flags.dont_write_bytecode):
            raise RuntimeError("please run with -I -B -S")
        group,tag = sys.argv[1:]
        total,checked = verify(group,tag)
        print("PASS",tag,"full dipole edges",total)
    except Exception as exc:
        tb = exc.__traceback__
        while tb.tb_next:
            tb = tb.tb_next
        print(type(exc).__name__,tb.tb_lineno)
        sys.exit(1)
