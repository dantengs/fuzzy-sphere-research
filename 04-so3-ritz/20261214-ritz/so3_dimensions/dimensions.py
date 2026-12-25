"""Conditional cylinder dimensions from already computed SO(3) Ritz levels."""
import argparse
import csv
from decimal import Context, Decimal, localcontext
from hashlib import sha256
import io
import os
from pathlib import Path
import sys
import tempfile

HEADER = ("N,S2,J2,T1,J1,DeltaS_J2,DeltaS_T1,DeltaS_J1,"
          "scale_T1_over_J2,scale_T1_over_J1,status_J2,status_T1,status_J1").split(",")


def _gap(point, key):
    source = "vac2" if key == "S2" else key
    depth = int(key[-1])
    pair = []
    for target in (source, "vac"+str(depth)):
        values = point["roots"][target]
        rank = point["ranks"][target]
        if type(rank) is not int or rank < 0 or rank > depth:
            raise ValueError("metric rank")
        if not isinstance(values,list) or len(values) != (depth if rank == depth else 0):
            raise ValueError("root shape")
        roots = [Decimal(s) for s in values]
        if not all(v.is_finite() for v in roots) or roots != sorted(roots):
            raise ValueError("root order")
        pair.append(roots)
    value = point["offsets"][key]
    if not all(pair):
        if value is not None:
            raise ValueError("missing root has an offset")
        return None
    reported = Decimal(value)
    delta = pair[0][int(key=="S2")] - pair[1][0]
    if not reported.is_finite() or abs(delta-reported) > Decimal("1e-60") * max(1,abs(delta)):
        raise ValueError("inconsistent offset")
    if key=="S2" and reported <= 0:
        raise ValueError("scalar roots not resolved")
    return reported


def _dimension(s, gap, protected):
    if s is None:
        return None, "MISSING_S"
    if gap is None:
        return None, "MISSING_SCALE"
    if gap <= 0:
        return None, "NONPOSITIVE_SCALE"
    return protected*s/gap, "CONDITIONAL"


def _scale_ratio(t,j):
    return 2*t/(3*j) if t is not None and t>0 and j is not None and j>0 else None


def compute(documents):
    """Calibrate each orbital count independently. No fitting across N."""
    rows = []
    seen = set()
    with localcontext(Context(prec=80)):
        for doc in documents:
            points = doc["points"]
            if (doc["schema"] != "so3-ritz/1" or doc["version"] != "1.0.0" or
                    doc["scalar_only"] is not False or doc["rank_cut"] != "1/1000000000" or
                    doc["model"] != {"g":1,"V0":1,"filling":"half","orbitals":[p["n"] for p in points]}):
                raise ValueError("requires full g=1 SO(3) Ritz data")
            for p in points:
                n = p["n"]
                if type(n) is not int or n<2 or n in seen:
                    raise ValueError("invalid or duplicate size")
                seen.add(n)
                s,j,t,k = (_gap(p, key) for key in ("S2","J2","T1","J1"))
                # Only this downstream conversion invokes the CFT hypothesis.
                dims,flags = zip(_dimension(s,j,2),_dimension(s,t,3),_dimension(s,k,2))
                rows.append((n,s,j,t,k,*dims,_scale_ratio(t,j),_scale_ratio(t,k),*flags))
    if not rows:
        raise ValueError("empty size list")
    return rows


def encode(rows):
    table = io.StringIO(newline="")
    writer = csv.writer(table, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows)
    return table.getvalue().encode("utf-8-sig")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if not args.out.parent.is_dir() or os.path.lexists(args.out):
        parser.error("a new output file in an existing directory is required")
    try:
        base = Path(__file__).resolve().parent
        # A release always has an embedded solver. The Git checkout uses
        # the explicitly named sibling package. Never search site-packages.
        root = base.parent if base.name=="so3_dimensions" and not (base/"SHA256SUMS").is_file() else base
        path = root/"so3_ritz"/"src"
        if not (path/"so3_ritz"/"__init__.py").is_file():
            raise ImportError("missing bundled solver")
        if (base/"SHA256SUMS").is_file():
            manifest = (base/"SHA256SUMS").read_text(encoding="ascii").splitlines()
            hashes = {name:key for key,name in (s.split("  ",1) for s in manifest)}
            for name in ["dimensions.py","verify_dimensions.py",*(
                    "so3_ritz/src/so3_ritz/"+name+".py" for name in
                    ("__init__","cli","solver","wick","orbitals","singlet"))]:
                if sha256((base/name).read_bytes()).hexdigest()!=hashes[name]:
                    raise ValueError("source integrity")
        sys.path[:0] = [str(path),str(base)]
        import verify_dimensions
        from so3_ritz import cli
        if (Path(cli.__file__).resolve() != (path/"so3_ritz"/"cli.py").resolve() or
                Path(verify_dimensions.__file__).resolve() != (base/"verify_dimensions.py").resolve()):
            raise ImportError("solver origin")
        raw = cli.document(args.n)
        rows = compute([raw])
        data = encode(rows)
        verify_dimensions.check_fresh(raw,data,args.n)
        with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
            staging = Path(tmp)/"report.csv"
            staging.write_bytes(data)
            os.link(staging,args.out)
    except Exception as exc:
        print("No confirmed CSV ("+type(exc).__name__+")", file=sys.stderr)
        return 1
    print("WROTE",len(rows),"SHA256",sha256(data).hexdigest())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
