"""Blind producer. A task contains only data-free definitions and one case."""
from hashlib import sha256
import json
from pathlib import Path

import os
# Keep the canonical rank/energy replay independent of the node selected by Slurm.
os.environ["OPENBLAS_CORETYPE"]="Haswell"

import numpy as np

HERE=Path(__file__).resolve().parent


def ensure(ok):
    if not ok:
        raise ArithmeticError("paired worker input")


def checksum(name):
    return sha256((HERE/name).read_bytes()).hexdigest()


def clean(n,run):
    from check_joint import check
    from verify_ritz import verify
    from solve import combined
    coverage=dict(S=0,J=0)
    def tracked(g,h,n,k,cut,item):
        verify(g,h,n,k,cut,item)
        coverage[k]+=1
    doc=combined(n,run,inspect=check,independent=tracked)
    # Independent retained-index average and canonical sum-minus-group.
    expected=2*(48*129+2*65)
    ensure(coverage==dict(S=expected,J=expected))
    doc["checked_solves"]=coverage
    for r in doc["rows"]+doc["replicates"]:
        info=r["statistics"]
        if info["accepted"]:
            ensure(info["estimate"]["value"]==info["full"]["values"][-1])
    return doc


def run(label,out):
    ensure(__debug__ and not any(out.iterdir()))
    case=json.loads((HERE/"cases.json").read_bytes())
    ensure(set(case)=={"sizes","kind"})
    sizes,mode=case["sizes"],case["kind"]
    ensure(sizes and sorted(set(sizes))==sizes and min(sizes)>=3 and max(sizes)<=12)
    ensure(np.finfo(np.longdouble).nmant+1>=64)
    arrays={}
    computed=[]
    if mode=="explicit":
        ensure(max(sizes)<=6)
        import exact_pattern
        names=["exact_pattern.py","charges.py","explicit.py","neutral.py"]
        for n in sizes:
            for k in ("S","J"):
                data=exact_pattern.calculate(n,k)
                for field,value in data.items():
                    if field=="norms":
                        # Preserve the classification at exactly the native cutoff.
                        hi=value.astype(np.float64)
                        lo=(value-hi.astype(np.longdouble)).astype(np.float64)
                        ensure(np.array_equal(hi.astype(np.longdouble)+lo,value))
                        value=np.stack((hi,lo))
                    elif field not in ("keys","counts"):
                        value=value.astype(np.float64)
                    arrays[str(n)+"_"+k+"_"+field]=value
    else:
        ensure(mode in ("sample","reverse"))
        ensure("popcnt" in Path("/proc/cpuinfo").read_text(encoding="ascii").split())
        import measure
        names=["orbit.cpp","spectrum.py","paired.cpp","measure.py","paired.so","native1.json"]
        build=json.loads((HERE/"native1.json").read_bytes())
        h=checksum("paired.so")
        flags=["-std=c++17","-O3","-Wall","-Wextra","-Werror","-mpopcnt","-ffp-contract=off",
               "-fno-fast-math","-fPIC","-shared","-Wl,-z,now"]
        ensure(build["schema"]=="so3-native/1" and build["compiler"]["flags"]==flags)
        ensure(build["images"]=={"paired.so":h} and build["identical_builds"]==2)
        ensure(build["inputs"]=={"so3_deep/capped/orbit.cpp":checksum("orbit.cpp"),
                                 "so3_deep/paired/paired.cpp":checksum("paired.cpp")})
        if mode=="sample":
            names+=["joint.py","solve.py","verify_ritz.py","check_joint.py"]
        for n in sizes:
            data=measure.measure(n,HERE/"paired.so",h,int(mode=="reverse"))
            if mode=="sample":
                before=measure.identity(data)
                computed.append(clean(n,data))
                ensure(measure.identity(data)==before)
            arrays.update({str(n)+"_"+k:v for k,v in data.items()})
    ensure(len(computed)==(len(sizes) if mode=="sample" else 0))
    for a in arrays.values():
        ensure(a.size and a.dtype in (np.dtype("uint32"),np.dtype("uint64"),np.dtype("float64")))
        ensure(np.isfinite(a).all())
    dest=out/"raw.npz"
    with dest.open("xb") as f:
        np.savez(f,**arrays)
    with dest.open("rb") as f:
        digest=sha256()
        for b in iter(lambda:f.read(1024*1024),b""):
            digest.update(b)
    result=dict(schema="so3-paired/1",case=case,label=label,meta={k:checksum(k) for k in names},
                measurements=digest.hexdigest(),rows=computed)
    with (out/"result.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(result,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n")
