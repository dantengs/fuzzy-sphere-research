"""All job inputs are source files plus a case of sizes and a method."""
import ctypes as ct
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLAGS = ["-std=c++17","-O3","-mpopcnt","-ffp-contract=off","-fno-fast-math",
         "-fPIC","-shared","-Wl,-z,now"]


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def library():
    src = HERE/"scale_norm.cpp"
    output = HERE/"scale_norm.so"
    record = json.loads((HERE/"native1.json").read_bytes())
    compiler = record["compiler"]
    if (record["schema"]!="so3-native/1" or record["identical_builds"]!=2 or
            compiler["flags"]!=FLAGS or record["images"][output.name]!=sha(output) or
            record["inputs"]["residual/scalar_norm.cpp"]!=sha(HERE/"scalar_norm.cpp") or
            record["inputs"]["scales/scale_norm.cpp"]!=sha(src)):
        raise RuntimeError("unverified shared library")
    lib = ct.CDLL(str(output))
    action = lib.scale_norm
    action.argtypes = [ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_size_t,
                       ct.POINTER(ct.c_uint64),ct.c_size_t]
    action.restype = ct.c_int
    return action,dict(source=sha(src),contact=sha(HERE/"scalar_norm.cpp"),compiler=compiler["compiler"],library=sha(output),flags=FLAGS)


def component(action,n,ell,t,side):
    out = (ct.c_double*24)()
    counts = (ct.c_uint64*5)()
    if action(n,ell,t,side,out,len(out),counts,len(counts)) or not all(map(isfinite,out)):
        raise ArithmeticError("probe component")
    def part(offset):
        return {k:[out[j:j+2],out[j+2:j+4]]
                for j,k in zip((offset,offset+4,offset+8),("G","B","K"))}
    return dict(t=t,counts=list(counts),low=part(12),**part(0))


def reference(n):
    import numpy as np
    from neutral import Shell
    source = Shell(n)
    result = dict(n=n)
    for key,x in (("J",source.a*source.current),("T",source.stress(source.a))):
        u = 2*n-1
        y = source.h(x)-u*x
        z = source.h(y)-u*y
        a = np.stack((x,y),axis=1)
        d = np.stack((y,z),axis=1)
        for v in (x,y,z):
            for residual in source.differences(v,key):
                r,norm = np.linalg.norm(residual),np.linalg.norm(v)
                if not isfinite(r) or not isfinite(norm) or r>5.e-9*max(1.,norm):
                    raise ArithmeticError("channel symmetry")
        result[key] = dict(G=(a.T@a).tolist(),B=(a.T@d).tolist(),K=(d.T@d).tolist())
    return result


def stream(action,n,side):
    result = dict(n=n)
    for ell,name in ((1,"J"),(2,"T")):
        start = 0 if not side else (2 if ell==2 and n==3 else 1)
        ts = range(start,start+ell+1)
        result[name] = [component(action,n,ell,t,side) for t in ts]
    return result


def run(label,out):
    case = json.loads((HERE/"cases.json").read_bytes())
    sizes = case["sizes"]
    if sorted(set(sizes))!=sizes or not sizes or min(sizes)<3 or max(sizes)>12 or any(out.iterdir()):
        raise ValueError("size or destination")
    if case["kind"]=="explicit":
        if set(case)!={"sizes","kind"} or max(sizes)>7:
            raise ValueError("explicit case")
        rows = [reference(n) for n in sizes]
        meta = dict(source=sha(HERE/"neutral.py"))
    elif case["kind"]=="stream" and set(case)=={"sizes","kind","leg"} and case["leg"] in (0,1):
        action,meta = library()
        rows = [stream(action,n,case["leg"]) for n in sizes]
    else:
        raise ValueError("mode")
    doc = dict(schema="so3-scales/1",case=case,label=label,meta=meta,rows=rows)
    with (out/"result.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(doc,sort_keys=True,allow_nan=False)+"\n")
