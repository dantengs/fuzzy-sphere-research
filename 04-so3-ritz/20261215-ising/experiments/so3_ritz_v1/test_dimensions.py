"""Synthetic, nonphysical pencils for blind reporting and negative tests."""
from copy import deepcopy
import csv
from fractions import Fraction
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import sys

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from publish_dimensions import AUX, ROOT, SCRATCH, make, validate_publication
from verify_dimensions import check_dimensions, _rational
from plotcheck import verify_positions


def fake(n, shape):
    """Choose integer centers and half widths. No model or solver called."""
    u = 2*n-1
    width = 0 if n==2 else (n*n if shape=="slope" else 7)
    center = width+2
    j0, r, t = center+2, width, center+3
    if shape=="separate":
        width = 0 if n==2 else n+3
        center = width+5
        j0,r,t = center+n%3+2, width-1 if width else 0, center+5+n%4
    if shape=="holes":
        if n==3:
            j0 = center
        if n==4:
            j0 = center-1
        if n==5:
            r = 0
        if n==6:
            t = None
        if n==12:
            width = 0
        if n==13:
            t = center-1
        if n==14:
            t = center
    q = {"n":n, "moments":{}, "ranks":{}, "roots":{}, "offsets":{}}
    for name,a,b in (("vac",center,width),("J",j0,r)):
        row = [1,a,a*a+b*b,a*a+b*b,a**3+3*a*b*b]
        q["moments"][name] = list(map(str,row))
        q["ranks"][name+"1"] = 1
        q["roots"][name+"1"] = [str(u*(1+a))]
        q["ranks"][name+"2"] = 2 if b else 1
        q["roots"][name+"2"] = [str(u*(1+a-b)),str(u*(1+a+b))] if b else []
    q["moments"]["T"] = ["1",str(t)] if t is not None else ["0","0"]
    q["ranks"]["T1"] = int(t is not None)
    q["roots"]["T1"] = [] if t is None else [str(u*(1+t))]
    q["offsets"] = dict(S2=str(2*width*u) if width else None,
                        T1=None if t is None else str((t-center)*u),
                        J1=str((j0-center)*u),
                        J2=str((j0-r-center+width)*u) if r and width else None)
    return q


def reject(callback,*args):
    try:
        callback(*args)
    except (ValueError,ArithmeticError,RuntimeError,AssertionError):
        return 1
    raise AssertionError("tamper was accepted")


def exercise(ticket):
    assert re.fullmatch("dimfixture[1-9][0-9]*",ticket)
    folder = SCRATCH/ticket
    folder.mkdir(exist_ok=False)
    sources = {p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest()
               for p in [Path(__file__),HERE/"publish_dimensions.py", HERE/"render_dimensions.py",HERE/"plotcheck.py",
                         AUX/"dimensions.py", AUX/"verify_dimensions.py"]}
    results = {}
    for shape in ("flat","slope","holes","separate"):
        docs = []
        for ns in [list(range(2,5)),list(range(5,14)),[14,15,16,17,20,24,32]]:
            docs.append(dict(schema="so3-ritz/1",version="1.0.0",scalar_only=False,
                             model=dict(g=1,V0=1,filling="half",orbitals=ns),
                             points=[fake(n,shape) for n in ns],rank_cut="1/1000000000"))
        payload,plot = make(docs)
        results[shape] = {"hashes":{},"plot":plot}
        for name,b in payload.items():
            (folder/(shape+"_"+name)).write_bytes(b)
            results[shape]["hashes"][name] = sha256(b).hexdigest()
        negative = 0
        assert _rational("1"+"0"*5000) == 10**5000
        from dimensions import compute
        coords = [list(v) for v in compute(docs)]
        coords[6][5] = 777777
        negative += reject(verify_positions,payload,coords)
        text = payload["dimensions.csv"].decode("utf-8-sig")
        for col in range(13):
            rows = list(csv.reader(io.StringIO(text)))
            rows[2][col] = "TAMPER" if col >= 10 else "-444444444"
            out = io.StringIO()
            csv.writer(out).writerows(rows)
            negative += reject(check_dimensions,docs,out.getvalue().encode("utf-8-sig"))
        negative += reject(check_dimensions,docs,text.encode())
        negative += reject(check_dimensions,docs[:-1],payload["dimensions.csv"])
        changed = deepcopy(docs)
        changed[1]["points"][0]["moments"]["vac"][2]="999999"
        negative += reject(check_dimensions,changed,payload["dimensions.csv"])
        changed = deepcopy(docs)
        changed[1]["points"][1]["offsets"]["S2"]="999999"
        negative += reject(make,changed)
        report = dict(payload)
        report["dimensions.md"] = report["dimensions.md"].replace(b"N = 12",b"N = 21")
        negative += reject(validate_publication,docs,report)
        results[shape]["rejections"] = negative
        assert negative == 19
    with (HERE/(ticket+".json")).open("x",encoding="utf8", newline="\n") as f:
        json.dump(dict(synthetic=True,results=results,sources=sources),f,indent=2,sort_keys=True)
        f.write("\n")
    print("SYNTHETIC DIMENSIONS VERIFIED",len(results),"TAMPERS REJECTED",
          sum(v["rejections"] for v in results.values()))


if __name__ == "__main__":
    exercise(sys.argv[1])
