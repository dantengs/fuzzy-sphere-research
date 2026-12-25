"""Read-only Cartan-pair check on approved dimension archives. No solver imports."""
import csv
from hashlib import sha256
import io
import json
from math import fsum, isfinite
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[3]
INPUT = {"filtered": ("Filtered-results.zip",list(range(3,8))),
         "extension": ("Extra-shell.zip",[8])}
HEADER = ("N verified_low_modes flags dE trial_count trial_w1 trial_w2 "
          "reference_count reference_weight same_cluster_weight "
          "max_trial_residual max_energy_discrepancy status").split()


def digest(b):
    return sha256(b).hexdigest()


def documents(batch):
    name, ns = INPUT[batch]
    ticket = batch+"1"
    ref = "experiments/so3_deep/"+batch+"/"+ticket+".json"
    pin = (ROOT/ref).read_bytes()
    assert pin == subprocess.run(["git","cat-file","blob","HEAD:"+ref],cwd=ROOT,
                                 capture_output=True,check=True).stdout
    cert = json.loads(pin)
    assert cert["archive"] == name and cert["ticket"] == ticket
    raw = (ROOT/("scratch/so3_"+batch)/ticket/name).read_bytes()
    assert digest(raw) == cert["sha256"]
    rows = []
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        b = z.read("sources.json")
        assert digest(b) == cert["sources"]
        src = json.loads(b)
        assert z.namelist() == sorted([*src["files"],"sources.json"])
        for g in src["groups"]:
            path = "raw/"+g["raw"]+".json"
            b = z.read(path)
            assert digest(b) == src["files"][path]
            doc = json.loads(b)
            assert doc["verified"] is True and doc["sizes"] == g["sizes"]
            assert g["calibration"] == doc["calibration"]
            assert digest(json.dumps(doc["assessments"],sort_keys=True,allow_nan=False,
                                     separators=(",",":")).encode("ascii")) == g["calibration"]
            rows.extend(doc["assessments"])
    assert [r["n"] for r in rows] == ns
    return rows


def row(a):
    end = a["trial_paths"]["J"][-1]
    e = end["roots"]
    w = a["connected"]["J"]["weights"]
    assert end["depth"] == 64 and 1 <= len(e) <= 2 and sorted(e) == e
    assert all(isfinite(v) for v in e)
    assert w is None or (len(w)==len(e) and min(w)>=0 and fsum(w)<=1.00000011)
    gap = e[1]-e[0] if len(e)==2 else None
    size = 2 if gap is not None and gap <= 1.e-8 else 1
    error = max(end[k][i] for i in range(size) for k in ("H","L2","C2","PH"))
    assert 0 <= error and isfinite(error)
    ref = a["reference"]
    modes = ref["modes"]
    raw = a["pre_rotation"]
    assert len(raw)==len(modes) and raw == sorted(raw)
    cid = 0
    ix = []
    for i,m in enumerate(modes):
        cid += int(i>0 and raw[i]-raw[i-1]>1.e-8)
        assert m["cluster"] == cid
        if (not m["cut"] and max(m["errors"].values())<1.e-7 and
            all(abs(m["labels"][key]-target)<1.e-7
                for key,target in zip(("L2","C2","PH"),(2,3,-1)))):
            ix.append(i)
    assert ix == ref["indices"]["J"]
    hit = [k for k in ix if modes[k]["cluster"]==modes[ix[0]]["cluster"]]
    p = ref["probes"].get("J",{}).get("weights")
    total = fsum(p[k] for k in hit) if hit and p is not None else None
    combined = fsum(w[:size]) if w is not None else None
    err = max((abs(x-modes[k]["E"]) for x in e[:size] for k in hit),default=None)
    if len(hit)!=2 or total is None or combined is None:
        status = "MISSING"
    elif error>=1.e-8 or err>=1.e-7:
        status = "UNRESOLVED"
    elif abs(total-combined)>1.e-5*max(1.,abs(total)):
        status = "MISMATCH"
    else:
        status = "TWO_AGREE" if size==2 else "ONE_AGREES"
    return [a["n"],a["verified_low_modes"],"|".join(a["flags"]),gap,size,
            w[0] if w else None,w[1] if w and len(w)==2 else None,
            len(hit),total,combined,error,err,status]


def generate(batch):
    stream = io.StringIO(newline="")
    w = csv.writer(stream,lineterminator="\n")
    w.writerow(HEADER)
    for a in documents(batch):
        line = row(a)
        assert len(line) == len(HEADER)
        w.writerow(line)
    return stream.getvalue().encode("utf-8-sig")


if __name__ == "__main__":
    try:
        if not (__debug__ and sys.flags.no_site and sys.flags.isolated
                and sys.flags.dont_write_bytecode):
            raise RuntimeError("use -I -B -S")
        group, = sys.argv[1:]
        data = generate(group)
        dest = ROOT/"scratch/so3_deep/cartan1"
        dest.mkdir(exist_ok=True)
        with (dest/(group+".csv")).open("xb") as h:
            h.write(data)
        print("SEALED",group,digest(data))
    except Exception as exc:
        tb=exc.__traceback__
        while tb.tb_next:
            tb=tb.tb_next
        print(type(exc).__name__,tb.tb_lineno)
        sys.exit(1)
