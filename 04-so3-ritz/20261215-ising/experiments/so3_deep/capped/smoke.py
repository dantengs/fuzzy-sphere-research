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
NAME = "so3-capped-2.1.0"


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
        expected = {"README.md","THEORY.md","SHA256SUMS","orbit.cpp","orbit.so","out.zip",
                    "run.py","spectrum.py","table.py"}
        assert root.is_dir() and not root.is_symlink() and set(d.iterdir())=={root}
        assert {f.name for f in root.iterdir()}==expected
        assert all(f.is_file() and not f.is_symlink() for f in root.iterdir())
        for name in sorted(expected):
            (root/name).unlink()
        root.rmdir()
        d.rmdir()


def main(archive,library):
    assert __debug__ and sys.flags.dont_write_bytecode and sys.flags.isolated and sys.flags.no_site
    assert os.environ["SLURM_CPUS_PER_TASK"]=="1" and Path.cwd().stat().st_mode&0o077==0
    job = os.environ["SLURM_JOB_ID"]
    assert re.fullmatch("[0-9]+",job) and Path("started.id").read_text().strip()==job
    code = Path(NAME+".zip").read_bytes()
    binary = Path("orbit.so").read_bytes()
    assert sha(code)==archive and sha(binary)==library
    keys = {"run.py","spectrum.py","table.py","orbit.cpp","README.md","THEORY.md"}
    with workspace() as d:
        with zipfile.ZipFile(io.BytesIO(code)) as z:
            assert z.namelist()==sorted(NAME+"/"+key for key in (keys|{"SHA256SUMS"}))
            assert z.testzip() is None
            z.extractall(d)
        root = Path(d)/NAME
        listing = (root/"SHA256SUMS").read_text().splitlines()
        hashes = {key:sha((root/key).read_bytes()) for key in sorted(keys)}
        assert listing==[hashes[key]+"  "+key for key in sorted(keys)]
        with (root/"orbit.so").open("xb") as h:
            h.write(binary)
        output = root/"out.zip"
        base=[PYTHON,"-I","-B","run.py","--n","3","4","5","--out",output.name,"--library-sha256"]
        def run(pin):
            return subprocess.run(base+[pin],cwd=root,capture_output=True,stdin=subprocess.DEVNULL,
                                  env=dict(os.environ,LC_ALL="C.UTF-8"),timeout=240)
        wrong=run("0"*64)
        assert wrong.returncode==1 and not output.exists() and not wrong.stdout
        assert wrong.stderr.splitlines()==[b"FAILED ValueError"]
        res = run(library)
        assert output.is_file() and not output.is_symlink()
        raw = output.read_bytes()
        sealed = seal(raw)
        assert res.returncode==0 and not res.stderr
        assert res.stdout.decode().strip()=="WROTE 3 SHELLS "+sha(raw)
        stamp = output.stat().st_mtime_ns
        check = run(library)
        assert check.returncode==2 and b"specify a new" in check.stderr and not check.stdout
        assert output.stat().st_mtime_ns==stamp and output.read_bytes()==raw
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert z.namelist()==["dimensions.csv","results.json"] and z.testzip() is None
            body,table = z.read("results.json"),z.read("dimensions.csv")
            doc = json.loads(body)
            rows = list(csv.DictReader(io.StringIO(table.decode("utf-8-sig"))))
        assert doc["version"]=="2.1.0" and len(rows)==72
        assert doc["sources"]=={**{k:h for k,h in hashes.items() if not k.endswith(".md")},"orbit.so":library}
        assert [r["n"] for r in doc["records"]]==[3,4,5]
        for entry,part in zip(doc["records"],(rows[:24],rows[24:48],rows[48:])):
            assert set(entry)=={"n","raw","studies"}
            assert [row["sector"] for row in entry["raw"]]==list("SJT")
            assert all(row["n"]==entry["n"] and row["library"]==library and row["leg"]==0 for row in entry["raw"])
            assert [step["cut"] for step in entry["studies"]]==[1.e-8,1.e-7,1.e-9]
            for i,row in enumerate(part):
                item=entry["studies"][i//8]
                step=item["estimates"][i%8]
                assert int(row["N"])==entry["n"] and int(row["depth"])==i%8+1
                assert float(row["cut"])==step["cut"]==item["cut"]
                assert row["flags"]=="|".join(step["flags"])
                for k in ("vacuum","s","j","t","DeltaS_J","DeltaS_T","ratio"):
                    assert (row[k]=="" if step[k] is None else float(row[k])==step[k])
        evidence = dict(job=job,node=socket.gethostname(),archive=archive,zip_sha256=sha(raw),sealed=sealed,
                        table=sha(table),source=sha(Path(__file__).read_bytes()),trial=sha(body),
                        library=library,sizes=[3,4,5],rows=len(rows),no_overwrite=True,pin_rejected=True)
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
