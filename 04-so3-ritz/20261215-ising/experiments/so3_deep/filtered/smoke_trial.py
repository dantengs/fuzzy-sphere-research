"""Smoke the isolated trial CLI on Slurm. Emit only one technical receipt."""
from contextlib import contextmanager
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import socket
import subprocess
import sys
import tempfile
import zipfile

PYTHON = "/nfs/work/researcher/venv_dqcp_v2/bin/python3"
NAME = "so3-symmetry-check-1.0.1"


def sha(x):
    return hashlib.sha256(x).hexdigest()


def canonical(value):
    return json.dumps(value,allow_nan=False,sort_keys=True,separators=(",",":")).encode()


def seal(raw):
    """Retain the exact raw output in the private job directory."""
    import sysconfig
    sys.path += ["/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages",
                 sysconfig.get_path("purelib"),sysconfig.get_path("platlib")]
    import cryptography
    assert cryptography.__version__=="36.0.1"
    from cryptography.fernet import Fernet
    key = Fernet.generate_key()
    encrypted = Fernet(key).encrypt(raw)
    for path,data in ((Path("trial.key"),key),(Path("trial.bin"),encrypted)):
        with path.open("xb") as h:
            h.write(data)
            h.flush()
            os.fsync(h.fileno())
        path.chmod(0o400)
        assert path.stat().st_mode&0o777==0o400 and path.read_bytes()==data
    assert Fernet(Path("trial.key").read_bytes()).decrypt(Path("trial.bin").read_bytes())==raw
    return sha(encrypted)


@contextmanager
def workspace():
    # A failed seal never removes the only copy. Keep failures and partial
    # outputs under the job directory, with umask 077 and a technical marker.
    d = Path(tempfile.mkdtemp(prefix=".private-",dir=Path.cwd()))
    assert d.resolve().parent==Path.cwd() and d.stat().st_mode&0o077==0
    try:
        yield d
    except BaseException:
        (d/"QUARANTINED").touch(exist_ok=False)
        raise
    else:
        root = d/NAME
        expected = {"README.md","SHA256SUMS","filters.py","ladder.py","neutral.py",
                    "out.zip","test_filters.py","trial.py"}
        assert root.is_dir() and not root.is_symlink() and set(d.iterdir())=={root}
        assert {f.name for f in root.iterdir()}==expected
        assert all(f.is_file() and not f.is_symlink() for f in root.iterdir())
        for name in sorted(expected):
            (root/name).unlink()
        root.rmdir()
        d.rmdir()


def main(archive):
    assert __debug__ and sys.flags.dont_write_bytecode and sys.flags.isolated and sys.flags.no_site
    assert os.environ["SLURM_CPUS_PER_TASK"]=="1" and Path.cwd().stat().st_mode&0o077==0
    job = os.environ["SLURM_JOB_ID"]
    assert re.fullmatch("[0-9]+",job) and Path("started.id").read_text().strip()==job
    code = Path(NAME+".zip").read_bytes()
    assert sha(code)==archive
    keys = {"trial.py","neutral.py","ladder.py","filters.py","test_filters.py","README.md"}
    with workspace() as d:
        with zipfile.ZipFile(io.BytesIO(code)) as z:
            assert z.namelist()==sorted(NAME+"/"+key for key in (keys|{"SHA256SUMS"}))
            assert z.testzip() is None
            z.extractall(d)
        root = Path(d)/NAME
        listing = (root/"SHA256SUMS").read_text().splitlines()
        assert listing==[sha((root/key).read_bytes())+"  "+key for key in sorted(keys)]
        cmd = [PYTHON,"-I","-B","trial.py","--n","3","4","--out","out.zip"]
        def run():
            return subprocess.run(cmd,cwd=root,capture_output=True,stdin=subprocess.DEVNULL,
                                  env=dict(os.environ,LC_ALL="C.UTF-8"),timeout=120)
        res = run()
        output = root/"out.zip"
        assert output.is_file() and not output.is_symlink()
        raw = output.read_bytes()
        sealed = seal(raw)
        assert res.returncode==0 and not res.stderr
        assert res.stdout.decode().strip()=="WROTE 2 SHA256 "+sha(raw)
        stamp = output.stat().st_mtime_ns
        check = run()
        assert check.returncode==2 and b"use a new ZIP path" in check.stderr and not check.stdout
        assert output.stat().st_mtime_ns==stamp and output.read_bytes()==raw
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert z.namelist()==["depths.csv","trial.json"] and z.testzip() is None
            body,table = z.read("trial.json"),z.read("depths.csv")
            doc = json.loads(body)
            rows = list(csv.DictReader(io.StringIO(table.decode("utf-8-sig"))))
        assert [r["n"] for r in doc]==[3,4] and len(rows)==20
        for entry,part in zip(doc,(rows[:10],rows[10:])):
            assert set(entry)=={"n","dim","paths","connected","termination","quadrupoles"}
            assert set(entry["paths"])=={"S","J","T"} and all(len(v)==10 for v in entry["paths"].values())
            assert [int(r["requested"]) for r in part]==[1,2,4,8,12,16,24,32,48,64]
            for i,row in enumerate(part):
                assert int(row["N"])==entry["n"] and row["verification"]=="TRIAL_ONLY"
                a,b,c = [entry["paths"][k][i] for k in ("S","J","T")]
                for name,info in zip(("S","J","T"),(a,b,c)):
                    assert int(row["actual_"+name])==info["actual"] and int(row["requested"])==info["depth"]
                x=a["roots"][0]
                s=a["roots"][1]-x if len(a["roots"])>=2 else None
                j,t=b["roots"][0]-x,c["roots"][0]-x
                vals = [x,s,j,t,(s/(j/2) if s is not None and j>0 else None),
                        (s/(t/3) if s is not None and t>0 else None),
                        (2*t/(3*j) if min(t,j)>0 else None),
                        a["H"][0],a["H"][1] if s is not None else None,b["H"][0],c["H"][0]]
                names = "vacuum s j t DeltaS_J DeltaS_T scale_ratio r0 rS rJ rT".split()
                for k,y in zip(names,vals):
                    assert row[k]=="" if y is None else abs(float(row[k])-y)<=1.e-14*max(1.,abs(y))
        evidence = dict(job=job,node=socket.gethostname(),archive=archive,zip_sha256=sha(raw),sealed=sealed,
                        table=sha(table),source=sha(Path(__file__).read_bytes()),trial=sha(canonical(doc)),
                        sizes=[3,4],rows=len(rows),no_overwrite=True)
    with Path("status.json").open("xb") as stream:
        stream.write(canonical(evidence)+b"\n")


if __name__=="__main__":
    try:
        main(*sys.argv[1:])
    except BaseException as exc:
        tb=exc.__traceback__
        while tb.tb_next:
            tb=tb.tb_next
        with Path("failure.txt").open("x") as log:
            print(type(exc).__name__,tb.tb_lineno,file=log)
        sys.exit(1)
