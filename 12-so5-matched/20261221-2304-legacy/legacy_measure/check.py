"""Feed two pre-existing physical layer sequences to the historical measurement API."""
from importlib.util import spec_from_file_location,module_from_spec
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from frontend import archive

HERE=Path(__file__).resolve().parent
PLAN=json.loads((HERE/"plan.json").read_text())
OLD=Path(PLAN["root"])
sys.path.insert(0,str(OLD.parent))
from so5_sphere_qmc import afqmc,angular,contact_measure,correlators,model
import so5_sphere_qmc

spec=spec_from_file_location("n5_reference",Path("evenfield/v1/audit.py"))
ref=module_from_spec(spec)
spec.loader.exec_module(ref)
eta=np.diag(np.tile([1.,-1.],5))
eye=np.eye(10)


def require(test,message):
    if not test:
        raise RuntimeError(message)


def audit_tables(est,raw,compare):
    w=np.zeros((3,9,5))
    for k,modes in enumerate((est.v0_modes,est.v2_modes,est.v4_modes)):
        require(len(modes)==9-4*k,"pair mode count")
        for s,lo,hi,a in modes:
            require(a.shape==(5,5) and a[hi-1,lo]>0,"CG endpoint phase")
            w[k,s]=a.sum(1)
            compare(f"pair_symmetry_{k}_{s}",a,a.T)
    compare("signed_CG",w,raw["w_anti"])
    compare("contact_CG",w[0],raw["w0"])
    (zero,z),(one,p)=angular.spherical_harmonic_bands(5)[1]
    require((zero,one)==(0,1),"harmonic bands")
    plus=np.diag(p,-1)
    Y=np.stack([np.kron(x,np.eye(2)) for x in (-plus.T,np.diag(z),plus)])
    C=np.zeros_like(Y)
    for i in range(3):
        C[i,raw["op_row"][9+i],np.arange(10)]=raw["op_value"][9+i]
    compare("signed_current",Y,eta@C)
    return Y


def main(out,index):
    require(index in (0,1),"fixed N5 cases only")
    case=PLAN["cases"][index]
    require(os.environ["SLURMD_NODENAME"]==case["node"],"original node")
    for module in (so5_sphere_qmc,afqmc,angular,contact_measure,correlators,model):
        require(Path(module.__file__).resolve().parent==OLD.resolve(),"incorrect source tree")
    folder=Path("evenfield")/("job-"+str(case["job"]))
    require(archive.digest(folder/"seal")==case["seal"],"original seal")
    subprocess.run(["sha256sum","--quiet","-c","seal"],cwd=folder,check=True)
    data=folder/"sealed"
    raw=archive.read(data/"original.bin")
    independent=archive.read(data/"pairs.bin")
    cfg=json.loads((data/"input.json").read_text())["config"]
    require((cfg["n"],cfg["dt"],cfg["slices"],cfg["g"],cfg["init_mode"])==
            (5,.04,200,1,case["mode"]) and raw["layers"].shape==(200,10,10),"case binding")
    require(np.array_equal(independent["pairs"],raw["pairs"]) and
            np.array_equal(independent["channels"],[[0,0],[0,2],[0,4]]+[[1,k] for k in range(5)]),
            "V and D reference order")
    steps=raw["layers"]
    defects=steps.conj().swapaxes(-1,-2)@eta@steps-eta
    pseudo=float(np.max(np.linalg.norm(defects,axis=(1,2))/
                        np.maximum(1.,np.linalg.norm(steps,axis=(1,2))**2)))
    require(pseudo<=PLAN["pseudo_limit"],"physical layers")
    layers=steps[:,None]
    errors={}
    def compare(key,a,b):
        errors[key]=ref.error(a,b)
    acc=correlators.CorrelatorAccumulator(5,1,200,.04,list(range(0,24,2)),
                                          n_anchors=1,avg_spatial=True)
    pairs=[(100-j,100+j) for j in range(12)]
    require(np.array_equal(raw["pairs"],pairs) and
            acc.step_map=={2*j:[pair] for j,pair in enumerate(pairs)},"pair location")
    Y=audit_tables(acc.estimator,raw,compare)
    trial=afqmc._trial(5,1)
    compare("up_trial",trial[0],eye[:,::2])
    compare("down_trial",correlators._trial_spin(5,1,1)[0],eye[:,1::2])
    # The old chain loop passes these same arrays after a sweep. Rebuild
    # them directly without creating an RNG, samplers or any new layers.
    left=afqmc._left_bases(layers,trial)
    right=correlators._right_qr_spin(layers,trial)
    acc.accumulate(layers,left_up=left,right_qr_up=right)
    old=acc.export_chain_means()
    require(old["count"]==1 and old["singlet_labels"]==["H_pair","V2_pair","V4_pair"],
            "legacy singlet layout")
    compare("tau",np.array(old["taus"]),np.arange(12)*.08)
    one=old["means_1pt_t1"]["singlet_S"][0]
    late=old["means_1pt_t2"]["singlet_S"][0]
    two=old["means_2pt"]["singlet_S"][0]
    j=old["means_2pt"]["current_J"][0]
    require(two.shape==(12,3,3),"ordered matrix")
    # Deliberately compare the real legacy API to the complex reference.
    # A significant unrepresented imaginary part would fail the same gate.
    for key,v,base,alt in (
            ("one",one,raw["singlet_one"][11::-1],independent["one"][:,:3]),
            ("late",late,raw["singlet_one"][11:],independent["late"][:,:3]),
            ("two",two,raw["singlet_two"],independent["two"][:,:3,:3])):
        compare(key+"_solver",v,base)
        compare(key+"_wick",v,alt)
    d=afqmc._transition_density(left[100],right[0][100])
    compare("midpoint",d[0],raw["middle"])
    h=contact_measure.ContactMeasurement(5,1)(d)[0,0]
    compare("energy_solver",h,raw["energy"][0])
    compare("energy_D0_V0",h,independent["one"][0,3]-independent["one"][0,0])
    # Compare both old Green APIs and both spin blocks against independent
    # endpoint propagation on the supplied physical layers.
    cache=correlators.PropagatorCache(layers)
    by_pair=dict(cache.iter_pairs(acc.unique_pairs))
    greens=np.array([[a[0] for a in by_pair[pair]] for pair in pairs])
    direct=np.array([[a[0] for a in cache.displaced_pair(*pair)] for pair in pairs])
    compare("green_APIs",greens,direct)
    up,down=ref.propagators(steps,0),ref.propagators(steps,1)
    compare("up_solver",greens[:,[2,0,6,4]],raw["greens"])
    compare("up_reference",greens[:,[2,0,6,4]],up)
    compare("down_reference",greens[:,[3,1,7,5]],down)
    # The old sigma_x combines both orientations. Do not use a factor-of-two
    # assumption for a particular field and a nonzero separation.
    positive=ref.current(5,up[:,2],down[:,3])
    negative=ref.current(5,down[:,2],up[:,3])
    def wick(g,h):
        return np.trace(Y.transpose(0,2,1)@g[:,None]@Y@h[:,None],axis1=-2,axis2=-1)
    compare("raising_M",wick(greens[:,6],greens[:,5]),positive)
    compare("lowering_M",wick(greens[:,7],greens[:,4]),negative)
    compare("raising_solver_M",positive,raw["components"][:,9:12])
    compare("raising_solver_mean",positive.mean(1),raw["spin"][:,3])
    compare("legacy_sigma_x",j,(positive+negative).mean(1))
    compare("legacy_minus_lowering",j-negative.mean(1),raw["spin"][:,3])
    np.savez(out/"sealed/legacy.npz",pairs=pairs,greens=greens,one=one,late=late,two=two,j=j,
             plus=positive,minus=negative,energy=h)
    report=dict(source=case,lock=archive.digest(out/"lock"),pseudo=pseudo,
                ordered=two.size,errors=errors,passed=max(errors.values())<PLAN["limit"],
                half_sigma_x_vs_raising_unmatched=ref.error(.5*j,raw["spin"][:,3]),
                largest_asymmetry=float(np.max(np.abs(two-two.swapaxes(1,2)))))
    archive.write_json(out/"checks.json",report)
    require(report["passed"],"legacy measurement mismatch")
    print("PASS",case["mode"],flush=True)


if __name__=="__main__":
    main(Path(sys.argv[1]),int(sys.argv[2]))
