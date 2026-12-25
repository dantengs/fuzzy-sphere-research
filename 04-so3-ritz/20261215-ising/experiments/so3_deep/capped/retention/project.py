"""Check retained-subspace nesting on authenticated post-release trial records."""
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import socket
import sys
import time
import zlib

import sysconfig


HERE=Path(__file__).resolve().parent
SITE=Path("/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages").resolve()
HOME=Path("/nfs/work/researcher")
THREADS=("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS",
         "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS")


def guard(event,args):
    if event in ("open","os.listdir","os.scandir") and isinstance(args[0],(str,bytes)):
        p=Path(os.fsdecode(args[0])).resolve()
        if p.is_relative_to(HOME) and not (p.is_relative_to(HERE) or p.is_relative_to(SITE)):
            raise PermissionError
    if event in ("os.system","socket.connect"):
        raise PermissionError


if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode and sys.flags.no_site):
    raise RuntimeError
assert Path.cwd().resolve()==HERE and HERE.stat().st_mode & 0o077==0
assert platform.python_version()=="3.9.25" and all(os.environ[k]=="1" for k in THREADS)
sys.addaudithook(guard)
sys.path += [str(SITE),sysconfig.get_path("purelib"),sysconfig.get_path("platlib")]
try:
    (HERE.parent/"__outside_snapshot__").read_bytes()
except PermissionError:
    pass
else:
    raise RuntimeError
import numpy as np
from threadpoolctl import threadpool_info

assert np.__version__=="2.0.2" and Path(np.__file__).resolve().is_relative_to(SITE)
REAL = np.longdouble
COLUMNS = "N leg cut depth sector root rank_old rank_new old new rise flag loss trace_loss min_mass upper margin".split()


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def sym(a):
    return (a+a.T)/2


def small(a):
    return np.asarray(sym(a),dtype=float)


def basis(g,step):
    lam,v=np.linalg.eigh(small(g))
    keep=lam>lam[-1]*step["cut"]
    r=int(keep.sum())
    assert r==step["rank"]>0 and len(step["metric"])==len(lam)
    assert np.max(abs(np.asarray(step["metric"])-lam))<1.e-10*max(1.,lam[-1])
    y=(v[:,keep]/np.sqrt(lam[keep])).astype(REAL)
    chol=np.linalg.cholesky(small(y.T@g@y))
    y=y@np.linalg.solve(chol.T,np.eye(r)).astype(REAL)
    assert np.max(abs(y.T@g@y-np.eye(r)))<1.e-7
    return y


def maximum(b,g):
    chol=np.linalg.cholesky(small(g))
    z=np.linalg.solve(chol,small(b))
    z=np.linalg.solve(chol,z.T)
    return float(np.linalg.eigvalsh(small(z))[-1])


def pair(n,leg,cut,d,key,series,matrices):
    prev,cur=series[d-2:d]
    w=(n-1)//2 if key=="S" else 1
    m=w*d
    g,b=[z[:m,:m] for z in matrices]
    assert cur["cut"]==prev["cut"]==cut and cur["depth"]==d and prev["depth"]==d-1
    y=basis(g,cur)
    u=2*n-1
    e=np.linalg.eigvalsh(small(y.T@b@y))+u
    kept=2 if key=="S" else 1
    for h in (prev,cur):
        assert len(h["roots"])==min(kept,h["rank"])
    for j in range(kept):
        line=[n,leg,cut,d,key,j,prev["rank"],cur["rank"]]
        old,new=[step["roots"][j]["energy"] if j<len(step["roots"]) else None for step in (prev,cur)]
        if new is not None:
            assert abs(new-e[j])<=1.e-7
        marked="NONNESTED_"+str(j) in cur["flags"]
        if old is None or new is None:
            assert not marked
            yield line+[old,new,None,0]+[None]*5
            continue
        assert marked==(new>old+1.e-7)
        k=j+1
        c=np.zeros((m,k),REAL)
        for h,r in enumerate(prev["roots"][:k]):
            c[:m-w,h]=np.asarray(r["coefficients"],REAL)+np.asarray(r["low"],REAL)
        assert np.max(abs(c.T@g@c-np.eye(k)))<=1.e-7
        assert abs(maximum(c.T@b@c,c.T@g@c)+u-old)<=1.e-7
        # Orthogonal projection in the physical metric. Correct for the
        # tiny finite-precision Gram defect of the whitened columns.
        rhs=y.T@(g@c)
        p=y@np.linalg.solve(small(y.T@g@y),np.asarray(rhs,float)).astype(REAL)
        diff=c-p
        loss=small(diff.T@g@diff)
        mass=small(p.T@g@p)
        assert np.max(abs(loss+mass-np.eye(k)))<=1.e-7
        low=float(np.linalg.eigvalsh(mass)[0])
        assert low>1.e-9
        upper=u+maximum(p.T@b@p,mass)
        margin=upper-new
        assert margin>=-1.e-7
        line.extend([old,new,new-old,int(marked),float(loss[j,j]),float(np.trace(loss)),low,upper,margin])
        assert all(np.isfinite(x) for x in line[6:])
        yield line


def rows(source):
    assert len(source)==2 and all([r["n"] for r in side]==list(range(3,13)) for side in source)
    for i,n in enumerate(range(3,13)):
        for leg,side in enumerate(source):
            item=side[i]
            mat={}
            for raw in item["raw"]:
                key=raw["sector"]
                assert raw["n"]==n and raw["leg"]==leg and key not in mat
                width=8*((n-1)//2 if key=="S" else 1)
                mat[key]=[sym(np.array(raw[t],REAL)+np.array(raw["tail"][t],REAL)) for t in "GB"]
                assert all(z.shape==(width,width) and np.isfinite(z).all() for z in mat[key])
            assert set(mat)==set("SJT")
            assert [trial["cut"] for trial in item["studies"]]==[1.e-8,1.e-7,1.e-9]
            for trial in item["studies"]:
                for depth in range(2,9):
                    for key in "SJT":
                        yield from pair(n,leg,trial["cut"],depth,key,trial["channels"][key],mat[key])


def run():
    assert np.finfo(REAL).nmant==63 and os.environ["SLURM_CPUS_PER_TASK"]=="1"
    begin=time.process_time()
    payload=(HERE/"trial.z").read_bytes()
    assert sys.argv[1:]==[sha(Path(__file__).read_bytes()),sha(payload)]
    records=json.loads(zlib.decompress(payload))
    data=list(rows(records))
    assert len(data)==1680 and all(len(r)==len(COLUMNS) for r in data)
    with (HERE/"depth.csv").open("x",newline="",encoding="utf-8") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(data)
    threads=[x["num_threads"] for x in threadpool_info() if x["user_api"]=="blas"]
    assert threads and set(threads)=={1}
    info=dict(threads=threads,nmant=int(np.finfo(REAL).nmant),source=sys.argv[1],payload=sys.argv[2],job=os.environ["SLURM_JOB_ID"],
              host=socket.gethostname(),python=platform.python_version(),numpy=np.__version__,
              cpu=time.process_time()-begin,peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              table=sha((HERE/"depth.csv").read_bytes()),rows=len(data))
    with (HERE/"run.json").open("x") as out:
        json.dump(info,out,sort_keys=True,allow_nan=False)


if __name__=="__main__":
    run()
