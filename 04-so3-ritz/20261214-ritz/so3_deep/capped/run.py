"""Linux command line, silent except for file counts, digests and failure type."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import sys
import tempfile


HERE=Path(__file__).resolve().parent
VERSION="2.1.0"


def solve(sizes,library_sha256=None):
    if not sizes or len(set(sizes))!=len(sizes) or any(type(n)!=int or not 3<=n<=16 for n in sizes):
        raise ValueError("use distinct integer sizes from 3 to 16")
    for k in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS",
              "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
        os.environ[k]="1"
    if not sys.platform.startswith("linux") or "popcnt" not in Path("/proc/cpuinfo").read_text().split():
        raise OSError("needs a Linux x86-64 CPU with POPCNT")
    sys.path.insert(0,str(HERE))
    expected=("orbit.cpp","orbit.so","spectrum.py","table.py","run.py")
    files={k:sha256((HERE/k).read_bytes()).hexdigest() for k in expected}
    manifest=HERE/"SHA256SUMS"
    if manifest.is_file():
        names=sorted((set(expected)-{"orbit.so"})|{"README.md","THEORY.md"})
        target=[sha256((HERE/k).read_bytes()).hexdigest()+"  "+k for k in names]
        if manifest.read_text(encoding="ascii").splitlines()!=target:
            raise ValueError("packaged source integrity")
    if library_sha256 is not None and files["orbit.so"]!=library_sha256:
        raise ValueError("compiled library SHA-256 mismatch")
    import spectrum
    import table
    if any(Path(m.__file__).resolve()!=HERE/(m.__name__+".py") for m in (spectrum,table)):
        raise ImportError("module collision")
    if spectrum.np.finfo(spectrum.np.longdouble).nmant<63:
        raise ArithmeticError("insufficient native working precision")
    records=[]
    for n in sizes:
        raw=[spectrum.kernel(n,k,expected=files["orbit.so"]) for k in spectrum.SECTORS]
        records.append(dict(n=n,raw=raw,studies=spectrum.study(raw)))
    csv=table.estimates((r["n"],r["studies"]) for r in records)
    data=table.encode(dict(version=VERSION,sources=files,records=records))
    return csv,data,table


def main():
    parser=argparse.ArgumentParser(description="Restricted-pole S spectrum for a half-filled shell")
    parser.add_argument("--n",type=int,nargs="+",required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--library-sha256",help="pin the locally compiled library before loading")
    args=parser.parse_args()
    if len(set(args.n))!=len(args.n) or any(not 3<=n<=16 for n in args.n):
        parser.error("use distinct integer sizes from 3 to 16")
    out=args.out.absolute()
    if out.suffix.lower() not in (".csv",".zip") or not out.parent.is_dir() or out.exists() or out.is_symlink():
        parser.error("specify a new .csv or .zip in an existing directory")
    csv,data,table=solve(args.n,args.library_sha256)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        draft=Path(tmp)/"result"
        if out.suffix.lower()==".zip":
            table.write_zip(draft,{"dimensions.csv":csv,"results.json":data})
        else:
            draft.write_bytes(csv)
        digest=sha256(draft.read_bytes()).hexdigest()
        os.link(draft,out)
    print("WROTE",len(args.n),"SHELLS",digest)


if __name__=="__main__":
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        sys.exit("Use python -I -B run.py --n 3 4 --out check.zip")
    try:
        main()
    except Exception as exc:
        print("FAILED",type(exc).__name__,file=sys.stderr)
        sys.exit(1)
