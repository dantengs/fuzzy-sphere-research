"""Optional offline wheel built only from the already tested standalone source ZIP."""
import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import os
import subprocess
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STORE = ROOT / "scratch/so3_ritz_v1"


def hash_of(b):
    return hashlib.sha256(b).hexdigest()


def main(ticket):
    record = json.loads((HERE/"build3.json").read_bytes())
    dest = STORE / ticket
    dist = dest / "dist"
    dest.mkdir(exist_ok=False)
    dist.mkdir()
    name = "so3-ritz-1.0.0"
    archive = (STORE/"build3"/(name+".zip")).read_bytes()
    assert hash_of(archive) == record["archive"]
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        for k,h in record["files"].items():
            raw = z.read(name+"/"+k)
            path = dest/"srcdist"/k
            assert path.resolve().is_relative_to(dest) and hash_of(raw)==h
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)
    env = dict(os.environ, PIP_DISABLE_PIP_VERSION_CHECK="1", PIP_NO_INDEX="1",
               PIP_NO_CACHE_DIR="1", SOURCE_DATE_EPOCH="1797177600")
    for op,args in (("build",["wheel","--no-build-isolation","-w","dist","./srcdist"]),
                    ("install",["install","--no-compile","--target","site",
                                "dist/so3_ritz-1.0.0-py3-none-any.whl"])):
        cmd = [sys.executable, "-I", "-B", "-m", "pip", "--isolated", "--disable-pip-version-check",
               "--no-cache-dir", args[0], "--no-index", "--no-deps", *args[1:]]
        with (dest/(op+".out")).open("xb") as log:
            subprocess.run(cmd, cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT,
                           timeout=90, check=True)
    wheel, = dist.iterdir()
    with zipfile.ZipFile(wheel) as z:
        assert z.testzip() is None and len(set(z.namelist())) == len(z.namelist())
        sources = {k[4:]:h for k,h in record["files"].items() if k.startswith("src/")}
        assert {k for k in z.namelist() if k.endswith(".py")} == set(sources)
        for k,h in sources.items():
            assert hash_of(z.read(k)) == h == hash_of((dest/"site"/k).read_bytes())
        info = "so3_ritz-1.0.0.dist-info/"
        entries = list(csv.reader(io.StringIO(z.read(info+"RECORD").decode())))
        assert sorted(row[0] for row in entries)==sorted(z.namelist())
        for file,signature,length in entries:
            if file != info+"RECORD":
                data = z.read(file)
                h = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
                assert signature=="sha256="+h and str(len(data))==length
        assert b"Requires-Dist:" not in z.read(info+"METADATA")
        assert b"so3-ritz = so3_ritz.cli:main" in z.read(info+"entry_points.txt")
    program = """import sys, pathlib
p=pathlib.Path("site").resolve()
sys.path.insert(0,str(p))
from so3_ritz import cli
assert pathlib.Path(cli.__file__).resolve().is_relative_to(p)
cli.main(["--version"])
"""
    result = subprocess.run([sys.executable,"-I","-B","-S","-c",program], cwd=dest,
                            timeout=30, capture_output=True, check=True)
    assert result.stdout.strip()==b"1.0.0" and not result.stderr
    doc = {"source":record["archive"],"wheel":hash_of(wheel.read_bytes()),
           "files":sources,"version":"1.0.0","ticket":ticket,"name":wheel.name}
    with (HERE/(ticket+".json")).open("x",encoding="utf8",newline="\n") as f:
        json.dump(doc, f,indent=2,sort_keys=True)
        f.write("\n")
    print("WHEEL VERIFIED",doc["wheel"])


if __name__ == "__main__":
    try:
        assert sys.argv[1] in ("wheel1","wheel2")
        main(sys.argv[1])
    except BaseException:
        sys.exit("WHEEL CHECK BLOCKED")
