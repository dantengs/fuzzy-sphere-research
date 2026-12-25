"""Explicit finite-shell supplement. No external spectrum, state or input file."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import zipfile


def relative(levels):
    """Convert with one common vacuum, leaving missing denominators blank."""
    a = levels["S"]["roots"]
    low = a[0]
    s = a[1]-low if len(a)>=2 else None
    j = levels["J"]["roots"][0]-low
    t = levels["T"]["roots"][0]-low
    values = [low,s,j,t,2*s/j if s is not None and j>0 else None,
            3*s/t if s is not None and t>0 else None,
            (t/3)/(j/2) if min(t,j)>0 else None]
    if not all(math.isfinite(v) for v in values if v is not None):
        fail('nonfinite conversion')
    return values


def fail(msg):
    raise RuntimeError(msg)


def trial(n):
    from neutral import Shell
    from ladder import diagnostic
    result,states = diagnostic(Shell(n))
    del states
    return result


def render(doc,depths):
    labels = ("S","J","T")
    out = StringIO(newline="")
    table = csv.writer(out,lineterminator="\n")
    table.writerow(("N requested actual_S actual_J actual_T vacuum s j t DeltaS_J DeltaS_T "
                    "scale_ratio r0 rS rJ rT verification").split())
    for r in doc:
        if set(r["paths"])!=set(labels) or not depths:
            fail("wrong sectors or missing depths")
        for k in labels:
            if [x["depth"] for x in r["paths"][k]]!=list(depths):
                fail("incomplete trajectory")
        for items in zip(*(r["paths"][k] for k in labels)):
            sectors = dict(zip(labels,items))
            if len({x["depth"] for x in items})!=1:
                fail("inconsistent stages")
            v,w,u = [x["H"] for x in items]
            table.writerow([r["n"],items[0]["depth"],*[x["actual"] for x in items],
                            *relative(sectors),v[0],v[1] if len(v)>1 else None,w[0],u[0],
                            "TRIAL_ONLY"])
    return {"depths.csv":out.getvalue().encode("utf-8-sig"),
            "trial.json":(json.dumps(doc,sort_keys=True,allow_nan=False)+"\n").encode("ascii")}


def verify(root):
    """Check the delivered sources before importing any trial module."""
    names = ["README.md","filters.py","ladder.py","neutral.py","test_filters.py","trial.py"]
    manifest = root/"SHA256SUMS"
    if manifest.is_symlink() or not manifest.is_file():
        fail("extract the complete CLI archive")
    lines = []
    for name in names:
        src = root/name
        if src.is_symlink() or not src.is_file():
            fail("missing source")
        lines.append(sha256(src.read_bytes()).hexdigest()+"  "+name+"\n")
    if manifest.read_bytes()!="".join(lines).encode():
        fail("source hash mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n",type=int,nargs="+",required=True,help="distinct N, 3 through 15, exponential cost")
    parser.add_argument("--out",type=Path,required=True,help="a new ZIP in an existing directory")
    args = parser.parse_args()
    if not (sys.flags.isolated and sys.flags.dont_write_bytecode and __debug__):
        parser.error("use python -I -B")
    if len(set(args.n))!=len(args.n) or min(args.n)<3 or max(args.n)>15:
        parser.error("use distinct integers in the representable range 3 through 15")
    dst = args.out
    if dst.suffix.lower()!=".zip" or dst.exists() or dst.is_symlink() or not dst.parent.is_dir():
        parser.error("use a new ZIP path")
    for key in ("OMP","OPENBLAS","MKL","BLIS","NUMEXPR"):
        os.environ[key+"_NUM_THREADS"]="1"
    os.environ["VECLIB_MAXIMUM_THREADS"]="1"
    root = Path(__file__).resolve().parent
    verify(root)
    sys.path.insert(0,str(root))
    from ladder import DEPTHS
    values = render([trial(n) for n in args.n],DEPTHS)
    with tempfile.TemporaryDirectory(dir=dst.parent) as d:
        tmp = Path(d)/"trial.zip"
        with zipfile.ZipFile(tmp,"x") as z:
            for name,b in sorted(values.items()):
                info = zipfile.ZipInfo(name)
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o100600 << 16
                z.writestr(info,b)
        with zipfile.ZipFile(tmp) as z:
            if z.namelist()!=sorted(values) or not all(z.read(k)==b for k,b in values.items()):
                fail("bad ZIP")
        sha = sha256(tmp.read_bytes()).hexdigest()
        os.link(tmp,dst)
    print("WROTE",len(args.n),"SHA256",sha)


if __name__=="__main__":
    try:
        main()
    except Exception as exc:
        print("CONTROL STOPPED",type(exc).__name__,file=sys.stderr)
        sys.exit(1)
