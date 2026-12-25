"""Run inside a single-use Slurm directory with one frozen portable ZIP."""
import csv
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile


def need(x):
    if not x:
        raise RuntimeError("portable smoke test")


def digest(x):
    return sha256(x).hexdigest()


def main(zipsha):
    need(__debug__ and sys.flags.no_site and sys.flags.isolated and sys.flags.dont_write_bytecode)
    need(os.environ["SLURM_CPUS_PER_TASK"]=="1")
    need(Path.cwd().stat().st_mode&0o077==0)
    name = "so3-spectrum-2.0.0"
    artifact = Path(name+".zip")
    need(digest(artifact.read_bytes())==zipsha)
    checks = {}
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as t:
        with zipfile.ZipFile(artifact) as archive:
            need(archive.testzip() is None)
            for filename in archive.namelist():
                need(filename.startswith(name+"/") and ".." not in filename and "\\" not in filename)
            archive.extractall(t)
        root = Path(t)/name
        listing = (root/"SHA256SUMS").read_text().splitlines()
        need(len(listing)==28)
        for line in listing:
            sha,key = line.split("  ",1)
            need(digest((root/key).read_bytes())==sha)
        for ext in ("csv","zip"):
            cmd = [sys.executable,"-I","-B","-S","so3_deep/run.py","--n","2","3","4","5",
                   "--out","probe."+ext]
            result = subprocess.run(cmd,cwd=root,capture_output=True,timeout=120,stdin=subprocess.DEVNULL)
            target = root/("probe."+ext)
            need(result.returncode==0 and target.exists() and not result.stderr)
            checks[ext] = digest(target.read_bytes())
            need(result.stdout.decode().strip()=="WROTE 4 SHA256 "+checks[ext])
        raw = (root/"probe.csv").read_bytes()
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        need([int(r["N"]) for r in rows]==[n for n in range(2,6) for _ in range(5)])
        with zipfile.ZipFile(root/"probe.zip") as z:
            need(z.namelist()==["estimates.csv","moments.json"] and z.testzip() is None)
            need(z.read("estimates.csv")==raw)
            doc = json.loads(z.read("moments.json"))
            need(len(doc)==4)
            reports = [q["report"] for q in doc]
            need([r["n"] for r in reports]==[2,3,4,5])
            checks["calibration"] = digest(json.dumps(reports,sort_keys=True,
                separators=(",",":"),allow_nan=False).encode("ascii"))
            checks["matrices"] = digest(json.dumps([q["matrix"] for q in doc],sort_keys=True,
                separators=(",",":"),allow_nan=False).encode("ascii"))
        for i,r in enumerate(rows):
            item = reports[i//5]["spaces"][r["space"]]
            for k,v in item["dimensions"].items():
                need(r["DeltaS_"+k]==(v or ""))
                need(r["status_"+k]==item["flags"][k])
    data = dict(schema="so3-smoke/1",source=zipsha,job=os.environ["SLURM_JOB_ID"],
                commands=2,entries=29,rows=20,hashes=checks,python=sys.version.split()[0])
    with Path("verified.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(data,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    try:
        main(sys.argv[1])
    except BaseException as exc:
        import traceback
        frames = [f.lineno for f in traceback.extract_tb(exc.__traceback__) if f.filename==__file__]
        Path("failed.json").write_text(json.dumps(dict(type=type(exc).__name__,frames=frames)))
        sys.exit(1)
