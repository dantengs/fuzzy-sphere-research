"""Single-size blind front end for the flat paired-sampler source release."""
import argparse
from contextlib import contextmanager
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import re
import resource
import stat
import sys
import traceback
import warnings
import zipfile

VERSION="2.2.0"
HERE=Path(__file__).resolve().parent
SOURCES=("README.md","run.py","paired.cpp","orbit.cpp","spectrum.py","paired_worker.py",
         "measure.py","solve.py","joint.py","check_joint.py","verify_ritz.py")


def require(value):
    if not value:
        raise ValueError("paired sampler integrity")


def encode(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def write(file,data):
    with file.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    require(file.read_bytes()==data)


def load(file):
    require(file.is_file() and not file.is_symlink())
    return file.read_bytes()


def settings(n,lib):
    require(type(n) is int and 3<=n<=12)
    require(platform.machine()=="x86_64" and sys.platform=="linux")
    cpu=set(Path("/proc/cpuinfo").read_text().split())
    require({"popcnt","avx2","fma"}<=cpu)
    require(re.fullmatch("[0-9a-f]{64}",lib) and lib==digest(load(HERE/"paired.so")))
    h={k:digest(load(HERE/k)) for k in sorted(SOURCES)}
    require(load(HERE/"SHA256SUMS")=="".join(v+"  "+k+"\n" for k,v in h.items()).encode())
    import numpy,scipy,cryptography
    require(numpy.finfo(numpy.longdouble).nmant>=63)
    return dict(version=VERSION,n=n,library=lib,files=h,python=platform.python_version(),
                numpy=numpy.__version__,scipy=scipy.__version__,cryptography=cryptography.__version__)


def calculate(spec):
    sys.path.insert(0,str(HERE))
    import paired_worker,measure,solve,joint,verify_ritz,check_joint,spectrum
    import numpy as np
    from threadpoolctl import threadpool_info
    for m in (paired_worker,measure,solve,joint,verify_ritz,check_joint,spectrum):
        require(Path(m.__file__).resolve()==HERE/(m.__name__+".py"))
    n=spec["n"]
    raw=measure.measure(n,HERE/"paired.so",spec["library"],0)
    before=measure.identity(raw)
    report=paired_worker.clean(n,raw)
    require(before==measure.identity(raw))
    libs=[x for x in threadpool_info() if x["user_api"]=="blas"]
    require(libs and all(x["num_threads"]==1 for x in libs))
    require(spec==settings(n,spec["library"]))
    f=io.BytesIO()
    np.savez_compressed(f,**raw)
    return {"measurements.npz":f.getvalue(),"report.json":encode(report),
            "arrays.json":encode(before),"blas.json":encode(libs)}


@contextmanager
def silent():
    # Include native code writing directly to stdout/stderr. A process
    # abort leaves an incomplete folder, never a successful receipt.
    sys.stdout.flush()
    sys.stderr.flush()
    with open(os.devnull,"wb") as null, warnings.catch_warnings():
        fds=[(fd,os.dup(fd)) for fd in (1,2)]
        try:
            for fd,_ in fds:
                os.dup2(null.fileno(),fd)
            warnings.simplefilter("error")
            yield
        finally:
            sys.stdout.flush()
            sys.stderr.flush()
            for fd,original in fds:
                os.dup2(original,fd)
                os.close(original)


def protect(folder,config,pin):
    from cryptography.fernet import Fernet
    require({x.name for x in folder.iterdir()}=={"freeze.json"})
    key=Fernet.generate_key()
    write(folder/"private.key",key)
    try:
        with silent():
            data=calculate(config)
        status="SEALED"
    except BaseException as exc:
        frames=[(Path(f.filename).name,f.lineno) for f in traceback.extract_tb(exc.__traceback__)]
        data={"failure.json":encode([type(exc).__name__,frames])}
        status="FAILED_SEALED"
    # The presence of an encrypted report does not imply that its gates passed.
    auth=dict(pin=pin,status=status,files={k:digest(v) for k,v in data.items()})
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("index.json",encode(auth))
        for k,v in data.items():
            z.writestr(k,v)
    token=Fernet(key).encrypt(buf.getvalue())
    write(folder/"sealed.bin",token)
    write(folder/"receipt.json",encode(dict(pin=pin,status=status,ciphertext=digest(token))))


def verify(folder,pin):
    from cryptography.fernet import Fernet
    require({x.name for x in folder.iterdir()}=={"private.key","receipt.json","freeze.json","sealed.bin"})
    require(all(x.lstat().st_mode & 0o077==0 and x.stat().st_uid==os.geteuid() for x in folder.iterdir()))
    key=load(folder/"private.key")
    token=load(folder/"sealed.bin")
    receipt=json.loads(load(folder/"receipt.json"))
    status=receipt["status"]
    require(status in ("SEALED","FAILED_SEALED") and
            receipt==dict(pin=pin,status=status,ciphertext=digest(token)))
    with zipfile.ZipFile(io.BytesIO(Fernet(key).decrypt(token))) as z:
        names=["measurements.npz","report.json","arrays.json","blas.json"] if status=="SEALED" else ["failure.json"]
        require(z.namelist()==["index.json"]+names)
        require(z.read("index.json")==encode(dict(pin=pin,status=status,files={k:digest(z.read(k)) for k in names})))
    print(status,pin,receipt["ciphertext"])
    return status=="SEALED"


def main():
    require(__debug__ and sys.flags.isolated and sys.dont_write_bytecode)
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
              "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
        os.environ[k]="1"
    os.environ["OPENBLAS_CORETYPE"]="Haswell"
    parser=argparse.ArgumentParser(description="Private paired S,J sampler")
    sub=parser.add_subparsers(dest="action",required=True)
    for task in ("freeze","sample","verify"):
        op=sub.add_parser(task)
        op.add_argument("folder",type=Path)
        if task=="freeze":
            op.add_argument("--n",type=int,required=True)
            op.add_argument("--library-sha256",required=True)
        else:
            op.add_argument("--pin",required=True)
    opt=parser.parse_args()
    out=opt.folder.absolute()
    require(not out.is_symlink() and out.resolve()==out and HERE not in (out,*out.parents))
    dest=out/"freeze.json"
    if opt.action=="freeze":
        spec=encode(settings(opt.n,opt.library_sha256))
        out.mkdir(mode=0o700)
        write(dest,spec)
        print("FROZEN",digest(spec))
        return True
    require(out.is_dir() and stat.S_IMODE(out.stat().st_mode)==0o700 and out.stat().st_uid==os.geteuid())
    b=load(dest)
    require(digest(b)==opt.pin)
    if opt.action=="sample":
        config=json.loads(b)
        require(b==encode(settings(config["n"],config["library"])))
        protect(out,config,opt.pin)
    return verify(out,opt.pin)


if __name__=="__main__":
    try:
        ok=main()
    except SystemExit:
        raise
    except BaseException as error:
        print("BLOCKED",type(error).__name__)
        ok=False
    sys.exit(0 if ok else 1)
