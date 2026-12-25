"""Assemble a standalone T experiment without modifying any production module."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FROZEN = "8db7ff3abfe1dd49e7ad35083ad0bfd90ef7f7f0"
INDEX = HERE/"snapshot.txt"


def files():
    seen = set()
    for row in INDEX.read_text(encoding="ascii").splitlines():
        h,dest,src = row.split("  ")
        for entry in (src,dest):
            if not entry.startswith(("v0.3.0/","v0.4.0/")) or ".." in Path(entry).parts:
                raise ValueError(entry)
        if dest in seen:
            raise ValueError(f"duplicate target {dest}")
        seen.add(dest)
        yield h,dest,src


def assemble(out=None, *, compare=None):
    if out is not None:
        out = out.resolve()
        if out.exists():
            raise FileExistsError(out)
    items = {}
    for h,dest,src in files():
        b = (ROOT/src).read_bytes()
        if sha256(b).hexdigest()!=h:
            raise ValueError(f"changed dependency {src}")
        if compare:
            ref = subprocess.check_output(["git","show",f"{compare}:{dest}"],cwd=ROOT)
            if b!=ref:
                raise ValueError(f"wrong frozen bytes {dest}")
        if dest.endswith(".py"):
            compile(b,dest,"exec")
        items[dest] = b
    if len(items)!=53:
        raise ValueError("incomplete frozen source manifest")
    hashes = "".join(f"{sha256(b).hexdigest()}  {p}\n" for p,b in sorted(items.items())).encode()
    if out is not None:
        out.mkdir(parents=True)
        for p,b in items.items():
            f = out/p
            f.parent.mkdir(parents=True,exist_ok=True)
            with f.open("xb") as writer:
                writer.write(b)
        (out/"source.sha256").write_bytes(hashes)
    print("FROZEN_FILES",len(items),"SOURCE_SHA256",sha256(hashes).hexdigest())


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="create a fresh, isolated snapshot")
    parser.add_argument("--compare",action="store_true",help="compare to the local frozen Git object")
    parser.add_argument("--sources",action="store_true",help="list input files for git archive")
    args = parser.parse_args()
    if args.sources:
        for _,_,src in files():
            print(src)
        for k in ("snapshot.txt","stage.py","worker.py","smoke.sbatch"):
            print((HERE/k).relative_to(ROOT).as_posix())
        print("qa/n6/cache.sha256")
    else:
        assemble(args.out,compare=FROZEN if args.compare else None)
