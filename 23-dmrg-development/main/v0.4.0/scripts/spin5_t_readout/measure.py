"""Read four physical means, never update the wave function or solve for eigenvalues."""
from time import perf_counter
START = perf_counter()

from collections import Counter
from importlib.metadata import version
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from seal import EXPECTED,G,HERE,METHODS,OBS,TOL,WARM,digest,load,need,read,save
from worker import forbidden,setup


def block2_state(driver,sites,target):
    """Wrap charged_verify's multiplicity arrays for pyblock2's untruncated MPS converter."""
    import numpy as np
    from pyblock2.algebra.core import MPS,SubTensor,Tensor
    from pyblock2.algebra.io import MPSTools
    from fsdmrg.verify_state import _label

    need(len(sites)==driver.n_sites==target[0] and target[1:]==(0,0,-4),"reflected T only")
    def q(tag):
        count,a,b,lz = tag
        return driver.bw.SX(count,a,a,b,b,lz)

    tensors,basis = [],[]
    for i,site in enumerate(sites):
        info = driver.ghamil.basis[i]
        basis.append(Counter({info.quanta[j]:int(info.n_states[j]) for j in range(info.n)}))
        blocks,used = [],set()
        for x,entries in site.items():
            local = q(x)
            need(basis[-1][local]==1,"expected one physical copy")
            for left,right,a in entries:
                key = left,x,right
                need(key not in used and a.ndim==2 and a.dtype==np.float64 and
                     np.isfinite(a).all(),"bad AB multiplicity block")
                used.add(key)
                labels = q(left),local,q(right)
                matrix = a[:,None,:]
                if i==0:
                    need(left==(0,0,0,0) and a.shape[0]==1,"wrong left boundary")
                    labels,matrix = labels[1:],matrix[0]
                if i==len(sites)-1:
                    need(right==target and a.shape[1]==1,"wrong right boundary")
                    labels,matrix = labels[:-1],matrix[...,0]
                blocks.append(SubTensor(q_labels=labels,reduced=matrix))
        need(blocks,"empty site")
        tensors.append(Tensor(blocks=blocks))
    mps = MPS(tensors=tensors)
    need(mps.get_left_dims()==mps.get_right_dims(),"inconsistent bond spaces")
    # A singlet is the lowest allowed internal spin, as inferred by to_block2.
    l,x = tensors[-1].blocks[0].q_labels
    need(_label((l+x)[0])==target,"converter would infer a different target")
    ket = MPSTools.to_block2(mps,basis,center=len(sites)-1,tag="TSPIN",left_vacuum=driver.vacuum)
    need(ket.dot==1 and ket.center==len(sites)-1 and _label(ket.info.target)==target,
         "wrong converted state")
    return ket


def restore(d,method,folder,meta,target):
    from warm import ab_state,spin_state
    from fsdmrg.verify_state import _label
    t = perf_counter()
    if method=="ab":
        original = ab_state(d,folder/"checkpoints",meta)
        ket = d.copy_mps(original,tag="TAB")
        ket,_ = d.adjust_mps(ket,dot=1)
        need(ket.dot==1 and _label(ket.info.target)==target,"wrong AB target")
        return ket,dict(restore_s=perf_counter()-t,split_s=0.,convert_s=0.)
    from spin_dmrg import charged_verify
    _,frames,x = spin_state(folder/"checkpoints",meta)
    restored = perf_counter()
    paths,label = charged_verify.state(meta["identity"]["N"],frames,x,
                                      tuple(meta["identity"]["single"]),reflect=True)
    need(label==target and len(paths)==1,"wrong Spin target")
    split = perf_counter()
    ket = block2_state(d,paths[0],target)
    return ket,dict(restore_s=restored-t,split_s=split-restored,convert_s=perf_counter()-split)


def attested(snapshot,method):
    expected = {}
    for line in (snapshot/"source.sha256").read_text().splitlines():
        h,k = line.split("  ",1)
        expected[k] = h
    modules = {}
    for name,m in tuple(sys.modules.items()):
        file = getattr(m,"__file__",None)
        if not file:
            continue
        if name.partition(".")[0] in ("fsdmrg","spin_dmrg","scripts","tools","native_gemm","env_batch"):
            path = Path(file).resolve()
            k = path.relative_to(snapshot).as_posix()
            need(digest(path)==expected[k],"wrong snapshot "+name)
            modules[name] = k
    need("fsdmrg.paired" in modules and "fsdmrg.ab" in modules,"missing AB backend")
    if method=="spin":
        need("spin_dmrg.charged_verify" in modules and "pyblock2.algebra.io" in sys.modules,
             "missing converter")
    for name in ("worker","design","warm"):
        need(Path(sys.modules[name].__file__).resolve()==WARM/(name+".py"),"unexpected adapter")
    return modules


def physical_means(d,ket,n,g,times):
    """Use the same unpenalized four first moments for a single AB state at fixed g."""
    from fsdmrg import ab,model,paired
    t = perf_counter()
    unit = d.get_identity_mpo()
    def average(mpo):
        return float(paired.matrix(d,[ket],mpo)[0,0])
    norm = average(unit)
    times["norm_s"] = perf_counter()-t
    need(abs(norm-1.)<TOL,"wrong input norm")
    print("NORM",norm)
    builders = dict(H=lambda:model.hamiltonian(n,g),P=lambda:model.pair_interaction(n),
                    L2=lambda:model.l_squared(n),C2=lambda:model.casimir_sp4(n))
    values = {}
    for name in OBS:
        t = perf_counter()
        mpo = ab.build_mpo(d,builders[name](),name=name)
        u = perf_counter()
        values[name] = average(mpo)/norm
        times[name+"_build_s"] = u-t
        times[name+"_contract_s"] = perf_counter()-u
        print("SCALAR",name,values[name],times[name+"_contract_s"])
        del mpo
    after = average(unit)
    need(abs(after-1.)<TOL and abs(after-norm)<TOL,"norm changed")
    return values,norm,after


def measure(job,method,tmp):
    snapshot = Path("snapshot").resolve()
    n = EXPECTED[job]
    nt = setup(snapshot,n,method,"check")
    from pyblock2.driver.core import DMRGDriver
    from fsdmrg import ab,verify_state
    DMRGDriver.dmrg = DMRGDriver.get_random_mps = forbidden
    verify_state._expand = forbidden
    versions = {k:version(k) for k in ("block2","numpy","scipy")}
    need(versions["block2"]=="0.5.4","unverified SDK")
    folder,meta,seal = load(job,method)
    target = (2*n,0,0,-4 if method=="spin" else 4)
    # Preserve the same allocation. Limit simultaneous operator workspaces on
    # the wider AB bond spaces obtained by branching the Spin(5) multiplets.
    workers = nt//2 if method=="spin" else nt
    d = ab.make_driver(n,*target[1:],scratch=tmp,n_threads=workers,n_mkl_threads=1,
                       stack_mem={6:1,8:3,10:8}[n]<<30)
    native_threads = int(d.bw.b.Global.threading.n_threads_global)
    need(native_threads==workers,"wrong block2 worker count")
    print("NATIVE_THREADS",native_threads)
    t = perf_counter()
    ket,times = restore(d,method,folder,meta,target)
    times["init_s"] = t-START
    times["load_and_conversion_s"] = perf_counter()-t
    print("RESTORED",target,method,times)
    values,norm,after = physical_means(d,ket,n,G[n],times)
    need(load(job,method)[2]==seal,"parent changed during measurement")
    # Compare with the separate, frozen QR proof only after reading all four scalars.
    qr = read(folder/"check.json")
    need(qr["manifest"]==seal[method]["manifest"] and qr["target"]==list(target)
         and qr["round"]==meta["rows"][-1],"different QR state")
    errors = {k:values[k]-qr["measured"][k] for k in OBS}
    result = dict(method=method,target=target,parent=seal,job=os.environ["SLURM_JOB_ID"],
                  revision=read("revision.json")["sha"],source=digest("inputs.sha256"),
                  versions=versions,modules=attested(snapshot,method),times=times,
                  native_threads=native_threads,
                  norm=norm,after=after,values=values,slope=-values["P"],error=errors,
                  elapsed_s=perf_counter()-START)
    save(Path("mean")/(method+".json"),result)
    need(all(abs(e)<TOL for e in errors.values()),"different from full QR measurement")
    print("VERIFIED",job,method,errors)


if __name__=="__main__":
    job,method = sys.argv[1:]
    need(job in EXPECTED and method in METHODS,"unrecognized job")
    with TemporaryDirectory(prefix="t-mean-") as tmp:
        measure(job,method,tmp)
