"""Read the same generation as S1, without loading its archived independent QR result."""
from time import perf_counter
START=perf_counter()

from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

from policy import G,HERE,ROLES,digest,need,order,read,save
from worker import forbidden,setup
from warm import published
sys.path.insert(0,str(HERE.parent/"spin5_t_readout"))
from measure import attested,physical_means

INDEX=HERE/"scalar_inputs.json"
ROOT=Path("/work/example/dqcp_dmrg/jt-onesite-1223")


def locked(root,seal,n,run):
    need(seal["tag"]==f"w{n}a" and seal["job"].isdecimal(),"unknown source")
    folder=root/seal["tag"]
    src=folder/"runs"/run
    strict=src/"strict.json"
    target=seal["runs"][run]
    need((folder/"job").read_text().strip()==seal["job"] and digest(strict)==target["strict"] and
         published(src,2)==target["manifest"],"source or checkpoint changed")
    r=read(strict)
    ident=r["identity"]
    need(ident["job"]==seal["job"] and ident["N"]==n and ident["g"]==G[n] and
         ident["role"]+ident["mode"]==run and ident["sector"]==ROLES[run[0]][0] and
         ident["nroots"]==1 and r["manifest"]==target["manifest"],"wrong state")
    return src,ident


def read_means(d,ket,target,n,g,times):
    from fsdmrg import verify_state
    t=perf_counter()
    state,_=d.adjust_mps(d.copy_mps(ket,tag="READ"),dot=1)
    need(state.dot==1 and verify_state._label(state.info.target)==target,"wrong converted charge")
    times["convert_s"]=perf_counter()-t
    return physical_means(d,state,n,g,times)


def main(n,run,phase):
    from step import resume
    rev=read("revision.json")
    need(phase=="mean" and rev["N"]==n and rev["g"]==G[n] and rev["group"]=="scalar" and
         rev["runs"]==order(n,"s1") and run in rev["runs"] and digest(INDEX)==rev["sealed"],"unknown test")
    snapshot=Path("snapshot").resolve()
    nt=setup(snapshot,n,"ab","check")
    from pyblock2.driver.core import DMRGDriver
    from fsdmrg import ab,verify_state
    DMRGDriver.dmrg=DMRGDriver.get_random_mps=verify_state._expand=forbidden
    need(version("block2")=="0.5.4","unrecognized block2")
    seal=read(INDEX)[str(n)]
    src,ident=locked(ROOT,seal,n,run)
    out=Path("runs")/run
    out.mkdir()
    target=(2*n,*ident["sector"])
    with TemporaryDirectory(prefix="jt-mean-") as tmp:
        d=ab.make_driver(n,*ident["sector"],scratch=tmp,n_threads=nt,n_mkl_threads=1,
                         stack_mem={6:1,8:3,10:8}[n]<<30)
        need(int(d.bw.b.Global.threading.n_threads_global)==nt,"native thread count")
        t=perf_counter()
        ket,_=resume(d,src,ident,2)
        u=perf_counter()
        times=dict(init_s=t-START,load_s=u-t)
        values,before,after=read_means(d,ket,target,n,G[n],times)
    need(locked(ROOT,seal,n,run)==(src,ident),"source modified during read")
    save(out/"mean-imports.json",attested(snapshot,"ab"))
    save(out/"mean.json",dict(job=os.environ["SLURM_JOB_ID"],revision=rev["sha"],source=digest("inputs.sha256"),
                             N=n,g=G[n],run=run,seal=seal["runs"][run],parent=seal["job"],target=target,
                             values=values,slope=-values["P"],before=before,after=after,times=times,
                             elapsed_s=perf_counter()-START))
    print("VERIFIED",n,run,phase,flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]),*sys.argv[2:])
