"""Fixed auxiliary fields only. No Monte Carlo updates, fits or spectrum inputs."""
from hashlib import sha256
from importlib.util import spec_from_file_location, module_from_spec
import json
from math import comb, sqrt
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.special import roots_legendre
from frontend import archive, config

HERE=Path(__file__).resolve().parent
PLAN=json.loads((HERE/"protocol.json").read_text())


def require(ok,reason):
    if not ok:
        raise RuntimeError(reason)


def error(actual,reference):
    a,b=np.asarray(actual),np.asarray(reference)
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all(),"shape or finiteness")
    return float(np.max(np.abs(a-b)/np.maximum(1.,np.abs(b))))


def initialize(cfg):
    # Independently reconstruct the sole PCG64 stream, including the digest
    # byte order. Zero initialization consumes no normals.
    key="dqcp-v2-pcn-v1\0{root_seed}\0{task_id}\0{chain_id}".format(**cfg).encode()
    g=np.random.Generator(np.random.PCG64(np.frombuffer(sha256(key).digest(),"<u4")))
    def state():
        x=g.bit_generator.state["state"]
        return np.frombuffer(x["state"].to_bytes(16,"little")+x["inc"].to_bytes(16,"little"),"<u8")
    start=state()
    n=cfg["n"]
    shape=(200,8*n*(2*n-1))
    field=np.zeros(shape) if cfg["init_mode"]=="zeros" else g.standard_normal(shape)
    return field,start,state()


def layers(n,field):
    # Independent dense products, one generator at a time. Reconstruct the
    # sphere grid with SciPy, direct binomials and no orbital gauge phase.
    points=2*n-1
    x,weights=roots_legendre(n)
    identity=np.eye(2*n)
    result=np.broadcast_to(identity,(200,2*n,2*n)).astype(complex)
    if not np.any(field):
        return result
    pauli=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
    factors=[]
    for z,w in zip(x,weights):
        for k in range(points):
            phi=2*np.pi*k/points
            u=np.array([sqrt(comb(n-1,a)*((1+z)/2)**(n-1-a)*((1-z)/2)**a)*np.exp(1j*a*phi)
                        for a in range(n)])
            orbital=np.outer(u,u.conj())
            for i,v in enumerate(pauli):
                scale=sqrt(.04*(.75 if i==0 else .25)*w/2)
                factors.append((scale,orbital,i,v))
    for col,(scale,orbital,i,v) in enumerate(factors+factors[::-1]):
        x=scale*field[:,col,None,None]
        if i in (0,3):
            delta=(np.cos(x)-1)*np.eye(2)+1j*np.sin(x)*v
        else:
            delta=(np.cosh(x)-1)*np.eye(2)+np.sinh(x)*v
        full=(orbital[None,:,None,:,None]*delta[:,None,:,None,:]).reshape(result.shape)
        result=result@(identity+full)
    return result


def propagators(steps,spin):
    # At cuts a<=b and U=B(b,a), use only the endpoint frames, with no
    # reuse of the solver's history, R solves or particle-hole conjugations.
    eye=np.eye(steps.shape[1])
    trial=eye[:,spin::2]
    r,l=[trial],[trial]
    for v,w in zip(steps,steps[::-1]):
        r.append(np.linalg.qr(v@r[-1])[0])
        l.append(np.linalg.qr(w.conj().T@l[-1])[0])
    blocks=[]
    for k in range(12):
        a,b=100-k,100+k
        u=eye
        for matrix in steps[a:b]:
            u=matrix@u
        left=l[200-b].conj().T
        h=r[a]@np.linalg.solve(left@u@r[a],left)
        blocks.append([u@h,h@u,u-u@h@u,h])
    return np.array(blocks)


def current(n,gu,hd):
    # A_m=Y_1m (x) I_valley. Direct Wick contraction with independently
    # propagated spin blocks, without the production sparse JA table.
    s=(n-1)/2
    m0=np.diag(np.arange(n)-s)
    plus=-np.diag([sqrt((n-1-i)*(i+1)/2) for i in range(n-1)],-1)
    a=np.array([np.kron(v,np.eye(2)) for v in (-plus.T,m0,plus)])*sqrt(3)/(s+1)
    return np.trace(a.transpose(0,2,1)@gu[:,None]@a@hd[:,None],axis1=-2,axis2=-1)


def tiny_exterior(steps,offsets):
    # Restricted to n=5. No occupation space is constructed at larger n.
    require(steps.shape==(200,10,10),"N5 reference only")
    import fixed
    from exact.basis import current as insertion
    spec=spec_from_file_location("scalar_reference",Path("scalar_pairs/v1/audit.py"))
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    moments=module.direct(steps,offsets)
    src,dst=fixed.states(5,5),fixed.states(6,4)
    ops=[insertion(5,src,dst,m) for m in (-1,0,1)]
    currents=[]
    for i in offsets:
        a,b=100-i,100+i
        r=fixed.slater(steps[:a])
        l=fixed.slater(steps[b:][::-1].conj().transpose(0,2,1)).conj()
        raised=np.stack([q@r for q in ops])
        for cut in range(a,b,6):
            u=fixed.path.segment(steps,cut,min(cut+6,b))
            raised=fixed.transfer(raised,u,1)
            r=fixed.transfer(r[None],u,0)[0]
        currents.append(np.einsum("ij,ij->i",np.stack([q@l for q in ops]),raised)/(l@r))
    return moments,np.array(currents)


def main():
    n,mode,build,blas=sys.argv[1:]
    n=int(n)
    job=Path("evenfield")/("job-"+os.environ["SLURM_JOB_ID"])
    private=job/"sealed"
    require(archive.digest("even_plan.json")==PLAN["parent_sha256"],"protocol hash")
    parent=json.loads(Path("even_plan.json").read_text())
    for path in ("p03/plan.json","pqham/v04/build/combined"):
        require(archive.digest(path)==parent["artifacts"][path],"frozen component")
    scalar=Path("scalar_pairs/job-43258/scalar_pairs")
    require(archive.digest(scalar)==PLAN["scalar_pairs_sha256"] and
            archive.digest("solver")==PLAN["reference_sha256"],"solver hashes")
    params=parent["field_check"]
    require(n in [5]+params["sizes"] and mode in ("zeros","gaussian"),"unregistered case")
    cfg=json.loads(Path("p03/plan.json").read_text())["mc"]
    cfg.update({k:params[k] for k in ("root_seed","task_id","chain_id")})
    cfg.update(n=n,relatives=list(range(0,n,2)),init_mode=mode)
    meta=config.prepare(cfg,private)
    source=private/"input.bin"
    for name in ("original","combined"):
        subprocess.run([Path(build)/name,source,blas,private/(name+".bin")],check=True)
    require(archive.digest(private/"original.bin")==archive.digest(private/"combined.bin"),"not byte-identical")
    out=archive.read(private/"original.bin")
    arrays=archive.read(source)
    for key,v in arrays.items():
        require(v.shape==out[key].shape and v.dtype==out[key].dtype and
                v.tobytes()==out[key].tobytes(),"input "+key)
    field,start,finish=initialize(cfg)
    require(np.array_equal(start,out["rng_state"]) and np.array_equal(finish,out["final_rng"]) and
            field.tobytes()==out["fields"].tobytes(),"initial field or RNG")
    require(np.array_equal(out["pairs"],np.array([[100-i,100+i] for i in range(12)])) and
            np.array_equal(out["relatives"],np.arange(0,n,2)),"cut or mode labels")
    require(np.array_equal(out["middle"],out["greens"][0,0]),"midpoint")
    tol=cfg["max_residual"]
    sign=np.diag(np.tile([1.,-1.],n))
    steps=out["layers"]
    defect=steps.conj().transpose(0,2,1)@sign@steps-sign
    pseudo=np.max(np.linalg.norm(defect,axis=(1,2))/np.maximum(1.,np.linalg.norm(steps,axis=(1,2))**2))
    require(pseudo<=tol and out["condition"][0]<=cfg["max_condition"] and
            max(out[key][0] for key in ("qr_residual","spread","projector_residual"))<=tol,"physical guard")
    expected=layers(n,field)
    up,down=propagators(expected,0),propagators(expected,1)
    jm=current(n,up[:,2],down[:,3])
    err=dict(layers=error(steps,expected),greens=error(out["greens"],up),
             jm=error(out["components"][:,9:12],jm),j=error(out["spin"][:,3],jm.mean(1)))
    archive.atomic(private/"greens.bin",archive.pack({k:out[k] for k in ("pairs","greens")}))
    timing=json.loads(subprocess.check_output([scalar,"greens",private/"greens.bin",private/"pairs.bin"]))
    m=archive.read(private/"pairs.bin")
    v=(n+1)//2
    labels=[[0,i] for i in range(0,n,2)]+[[1,i] for i in range(n)]
    require(np.array_equal(m["channels"],labels) and np.array_equal(m["pairs"],out["pairs"]),"reference order")
    a,b,c=m["one"],m["late"],m["two"]
    require(a.shape==b.shape==(12,v+n) and c.shape==(12,v+n,v+n),"moment shapes")
    num=2*n*(2*n-1)
    err.update(one=error(out["singlet_one"][11::-1],a[:,:v]),
               late=error(out["singlet_one"][11:],b[:,:v]),
               two=error(out["singlet_two"],c[:,:v,:v]),
               energy=error(out["energy"][0],b[0,v]-b[0,0]),
               number_a=error(a[:,v:].sum(1),np.full(12,num)),
               number_b=error(b[:,v:].sum(1),np.full(12,num)),
               sum_row=error(c[:,:,v:].sum(2),num*b),sum_col=error(c[:,v:,:].sum(1),num*a))
    if v>=4:
        err.update(v6_row=error(out["singlet_two"][:,3],c[:,3,:v]),
                   v6_col=error(out["singlet_two"][:,:,3],c[:,:v,3]))
    if n==5:
        offsets=[0,5,11]
        reference,jref=tiny_exterior(steps,offsets)
        np.savez(private/"exterior.npz",**reference,jm=jref)
        for key,values in reference.items():
            err["exterior_"+key]=error(m[key][offsets],values)
        err.update(exterior_jm=error(out["components"][offsets,9:12],jref),
                   exterior_j=error(out["spin"][offsets,3],jref.mean(1)),
                   exterior_energy=error(out["energy"][0],reference["late"][0,v]-reference["late"][0,0]))
    passed=max(err.values())<PLAN["cutoff"]
    report=dict(n=n,mode=mode,channels=labels[:v],pairs=12,ordered_entries=12*v*v,
                bitwise=True,simd=True,initial_state=True,pseudo=float(pseudo),guards=True,
                input_sha256=meta["input_sha256"],parent=PLAN["parent_sha256"],
                lock=archive.digest(job/"lock"),timing=timing,errors=err,passed=passed)
    archive.write_json(job/"checks.json",report)
    require(passed,"fixed-field cutoff")
    print("PASS",flush=True)


if __name__=="__main__":
    main()
