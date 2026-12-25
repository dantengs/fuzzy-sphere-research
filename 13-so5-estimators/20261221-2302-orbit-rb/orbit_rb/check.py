"""Two frozen initial fields. No access to any chain, spectrum or prediction."""
from importlib.util import spec_from_file_location,module_from_spec
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from frontend import archive
from validation.path import bridges
from orbit import SHAPES, evaluate, flip, require

PLAN=json.loads(Path(__file__).with_name("plan.json").read_text())
spec=spec_from_file_location("field_reference",Path("evenfield/v1/audit.py"))
ref=module_from_spec(spec)
spec.loader.exec_module(ref)
eta=np.diag(np.tile([1.,-1.],5))
eye=np.eye(10)
rot=np.asarray(bridges(5,.9))


def conjugate(x):
    y=x.copy()
    odd=np.diag(eta)[:,None]!=np.diag(eta)[None,:]
    y[:100,odd]=-y[:100,odd]
    return y


def weights(layers):
    # Independent 200-step one-sided QR with the original three insertions.
    q=np.broadcast_to(eye[:,::2],(3,10,5))
    logs=np.zeros(3)
    for i,b in enumerate(layers):
        q,r=np.linalg.qr((rot@b if i==99 else b)@q)
        logs+=2*np.linalg.slogdet(r)[1]
    logs+=2*np.linalg.slogdet(q[:,::2])[1]
    logW=np.logaddexp.reduce(logs+np.log([1.,.125,.125]))
    return logs,logW


def audit(i,exe,blas,job):
    source=Path("evenfield")/("job-"+str(43290+i))
    require(archive.digest(source/"seal")==PLAN["source_seals"][i],"source seal")
    subprocess.run(["sha256sum","--quiet","-c","seal"],check=True,cwd=source)
    folder=source/"sealed"
    source_input=folder/"input.bin"
    old=archive.read(folder/"original.bin")
    expected=dict(one=old["singlet_one"][11::-1],late=old["singlet_one"][11:],
                  two=old["singlet_two"],jm=old["components"][:,9:12],j=old["spin"][:,3],
                  energy=old["energy"][0],logW=old["target"][0],ratio=old["reweight"][0],
                  layers=old["layers"],greens=old["greens"])
    x=old["fields"]
    y=flip(x)
    require(flip(y).tobytes()==x.tobytes() and np.array_equal(x*x,y*y),"HS involution")
    path,factors,num=evaluate(exe,source_input,blas,np.stack([x,y]),"fields")
    original,other=path
    for k,v in expected.items():
        require(original[k][0].tobytes()==v.tobytes(),"original replay "+k)
    require(conjugate(other["layers"][0]).tobytes()==old["layers"].tobytes(),"layer involution")
    # Also exercise the compact, layer-only path on exactly these two inputs.
    q,f,t=evaluate(exe,source_input,blas,original["layers"])
    for u,v in zip(q,path):
        for key in u:
            require(u[key].tobytes()==v[key].tobytes(),"compact replay "+key)
    require(f.tobytes()==factors.tobytes() and
            all(t[k].tobytes()==num[k].tobytes() for k in SHAPES),"conditional replay")
    name=["zero","gaussian"][i]
    private=job/"sealed"/name
    private.mkdir()
    np.savez(private/"orbit.npz",**{str(j)+"_"+k:u for j,v in enumerate(path) for k,u in v.items()},
             **num,factors=factors)
    errors={}
    def compare(key,a,b):
        errors[key]=ref.error(a,b)
    compare("bridge_geometry",old["bridges"],rot[1:])
    for key in original:
        compare("F_"+key,other[key],original[key][::-1])
    require(np.all(original["condition"]<=1e10) and
            all(np.all(original[k]<=1e-11) for k in ("spread","qr","projector")),"Green guards")
    # Reconstruct the flipped layers independently of both production routes.
    dense=ref.layers(5,y)
    compare("flipped_dense_layers",original["layers"][1],dense)
    up,down=ref.propagators(dense,0),ref.propagators(dense,1)
    compare("flipped_dense_green",original["greens"][1],up)
    jm=ref.current(5,up[:,2],down[:,3])
    archive.atomic(private/"greens.bin",archive.pack(dict(greens=original["greens"][1])))
    subprocess.run(["scalar_pairs/job-43258/scalar_pairs","greens",private/"greens.bin",
                    private/"pairs.bin"],check=True,stdout=subprocess.DEVNULL)
    m=archive.read(private/"pairs.bin")
    flipped=dict(one=m["one"][:,:3],late=m["late"][:,:3],two=m["two"][:,:3,:3],
                 jm=jm,j=jm.mean(1),energy=m["one"][0,3]-m["one"][0,0])
    for k in SHAPES:
        compare("flipped_"+k,original[k][1],flipped[k])
    # Test all three rotations separately, including their ordering relative
    # to eta. No determinant ratio enters the actual production estimator.
    branch,W=map(np.asarray,zip(*(weights(b) for b in (old["layers"],dense))))
    w=branch[:,0]
    det=[]
    for op in (rot,rot@eta):
        det.append(2*np.linalg.slogdet(eye+(op-eye)@old["middle"])[1])
    log_errors=dict(midpoint=float(np.max(abs(np.array(det)-(branch-w[0])))),
                    logW=float(np.max(abs(original["logW"]-W))),
                    logw=float(np.max(abs(original["logw"]-w))))
    require(np.isfinite(list(log_errors.values())).all(),"nonfinite log weights")
    p=np.exp(W-np.logaddexp.reduce(W))
    r=np.exp(w-W)
    coeff=np.exp(w-np.logaddexp.reduce(W))
    compare("ratio",original["ratio"],r)
    compare("coeff",factors[0,:2],coeff)
    compare("denominator",factors[0,2],np.sum(coeff))
    compare("conditional_denominator",factors[0,2],p@r)
    compare("invariant_denominator",factors[1,2],factors[0,2])
    compare("exchange_coefficients",factors[1,:2],factors[0,1::-1])
    if not i:
        compare("singleton_denominator",factors[0,2],expected["ratio"])
    for k in SHAPES:
        a=original[k]
        compare("invariant_"+k,num[k][1],num[k][0])
        compare("physical_"+k,num[k][0],np.einsum("i,i...->...",coeff,a))
        compare("conditional_"+k,num[k][0],np.einsum("i,i,i...->...",p,r,a))
        if not i:
            compare("singleton_"+k,num[k][0],expected["ratio"]*expected[k])
    if i:
        limit=PLAN["limits"]["nontrivial_min"]
        require(abs(W[0]-W[1])>limit and abs(r[0]-r[1])>limit and abs(p[0]-p[1])>limit and
                all(np.max(abs(original[k][0]-original[k][1]))>limit for k in ("layers","greens","two")),
                "trivial Gaussian transformation")
    else:
        require(np.array_equal(x,y) and np.array_equal(original["layers"][0],original["layers"][1]),
                "not a fixed point")
    passed=max(errors.values())<PLAN["limits"]["strict_scaled"] and max(log_errors.values())<PLAN["limits"]["strict_absolute_log"]
    report=dict(source=43290+i,original_bytewise=True,compact_bytewise=True,involution=True,
                physical_guards=True,nontrivial=bool(i),log_errors=log_errors,errors=errors,
                orbit_probability=p.tolist(),ratio=r.tolist(),passed=passed)
    archive.write_json(job/(name+".json"),report)
    require(passed,"orbit identity or reference failed")
    print(name,"PASS",flush=True)


if __name__=="__main__":
    job=Path("orbit_rb")/("job-"+os.environ["SLURM_JOB_ID"])
    for i in (0,1):
        audit(i,*sys.argv[1:],job)
