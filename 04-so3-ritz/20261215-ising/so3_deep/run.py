"""Write calibrated finite-size trial estimates in a new CSV or ZIP."""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import zipfile

BASE = Path(__file__).resolve().parent.parent
MARKS = ("J2","T2","J1","T1","Jblock","Tblock")
SPACES = ("shared2","pair","shared1","all1","all2")


def table(reports):
    buf = io.StringIO(newline="")
    out = csv.writer(buf,lineterminator="\n")
    out.writerow(["N","space","vacuum","s",*MARKS,
                  *("DeltaS_"+k for k in MARKS),*("status_"+k for k in MARKS),
                  "scale_T2_over_J2","scale_T1_over_J1"])
    for row in reports:
        for name in SPACES:
            p = row["spaces"][name]
            out.writerow([row["n"],name,p["vacuum"],p["s"],
                          *(p[key][k] for key in ("gaps","dimensions","flags") for k in MARKS),
                          row["scales"]["T2_over_J2"],row["scales"]["T1_over_J1"]])
    return buf.getvalue().encode("utf-8-sig")


def solve(sizes):
    """Construct the two problems independently and calibrate only at the end."""
    if not sizes or len(set(sizes))!=len(sizes) or any(type(n) is not int or n<2 for n in sizes):
        raise ValueError("orbital counts must be distinct integers >=2")
    expected = ["so3_deep/"+f+".py" for f in ("__init__","pairs","projected","ritz","calibrate","run")]
    expected += ["so3_ritz/src/so3_ritz/"+f+".py" for f in
                 ("__init__","cli","solver","wick","orbitals","singlet")]
    manifest = BASE/"SHA256SUMS"
    hashes = ({name:h for h,name in (s.split("  ",1) for s in manifest.read_text(
              encoding="ascii").splitlines())} if manifest.is_file() else None)
    for name in expected:
        path = BASE/name
        if not path.is_file():
            raise FileNotFoundError("missing bundled solver")
        if hashes is not None and hashes[name]!=hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError("solver digest")
    sys.path[:0] = [str(BASE),str(BASE/"so3_ritz"/"src")]
    from so3_deep.projected import project
    from so3_deep.ritz import solve_matrices
    from so3_deep.calibrate import calibration
    from so3_ritz.cli import document
    for module in (project,solve_matrices,calibration,document):
        if not Path(sys.modules[module.__module__].__file__).resolve().is_relative_to(BASE):
            raise ImportError("solver origin")
    result = []
    for n in sizes:
        data,meta = project(n)
        levels = solve_matrices(data)
        point, = document([n])["points"]
        report = calibration(n,levels,point)
        raw = {"columns":data["columns"],**{k:[list(map(str,v)) for v in data[k]] for k in ("G","H")}}
        result.append(dict(report=report,levels=levels,matrix=raw,reference=point,cost=meta))
    return result


def main(argv=None):
    parse = argparse.ArgumentParser(description=__doc__)
    parse.add_argument("--n",type=int,nargs="+",required=True)
    parse.add_argument("--out",type=Path,required=True,help="new .csv or .zip in an existing folder")
    args = parse.parse_args(argv)
    if any(n<2 for n in args.n) or len(set(args.n))!=len(args.n):
        parse.error("expected distinct orbital counts >=2")
    if (not args.out.parent.is_dir() or os.path.lexists(args.out)
            or args.out.suffix.lower() not in (".csv",".zip")):
        parse.error("use a new CSV or ZIP path")
    try:
        result = solve(args.n)
        data = table([p["report"] for p in result])
        with tempfile.TemporaryDirectory(dir=args.out.parent) as location:
            staging = Path(location)/"report"
            if args.out.suffix.lower()==".zip":
                with zipfile.ZipFile(staging,"x",compression=zipfile.ZIP_DEFLATED) as z:
                    z.writestr("estimates.csv",data)
                    z.writestr("moments.json",json.dumps(result,sort_keys=True,allow_nan=False,indent=2)+"\n")
            else:
                staging.write_bytes(data)
            digest = hashlib.sha256(staging.read_bytes()).hexdigest()
            os.link(staging,args.out)
    except Exception as exc:
        print("No confirmed output ("+type(exc).__name__+")",file=sys.stderr)
        return 1
    print("WROTE",len(result),"SHA256",digest)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
