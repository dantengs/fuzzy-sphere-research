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
    src = HERE/"scalar_norm.cpp"
    output = HERE/"scalar_norm.so"
    record = json.loads((HERE/"native1.json").read_bytes())
    compiler = record["compiler"]
    if (record["schema"]!="so3-native/1" or record["identical_builds"]!=2 or
            compiler["flags"]!=FLAGS or record["images"][output.name]!=sha(output) or
            record["inputs"]["residual/scalar_norm.cpp"]!=sha(HERE/"scalar_norm.cpp")):
        raise RuntimeError("unverified shared library")
    lib = ct.CDLL(str(output))
    action = lib.scalar_norm
    action.argtypes = [ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_size_t,
                       ct.POINTER(ct.c_uint64),ct.c_size_t]
    action.restype = ct.c_int
    return action,dict(source=sha(src),compiler=compiler["compiler"],library=sha(output),flags=FLAGS)


def evaluate(action,n,leg):
    width = 2*(1+(n+1)//2)
    buf = (ct.c_double*(3*width*width))()
    meta = (ct.c_uint64*4)()
    if action(n,leg,buf,len(buf),meta,len(meta))!=0 or not all(map(isfinite,buf)):
        raise ArithmeticError("full-action contraction")
    row = dict(n=n,counts=list(meta))
    for k,name in enumerate(("G","B","K")):
        i = k*width*width
        row[name] = [buf[j:j+width] for j in range(i,i+width*width,width)]
    return row


def run(label,out):
    case = json.loads((HERE/"cases.json").read_bytes())
    sizes = case["sizes"]
    if sorted(set(sizes))!=sizes or not sizes or min(sizes)<3 or max(sizes)>12 or any(out.iterdir()):
        raise ValueError("size or destination")
    if case["kind"]=="exact":
        if set(case)!={"sizes","kind"} or max(sizes)>6:
            raise ValueError("explicit case")
        from explicit_k import explicit
        rows = [explicit(n) for n in sizes]
        meta = dict(source=sha(HERE/"explicit_k.py"))
    elif case["kind"]=="stream" and set(case)=={"sizes","kind","leg"} and case["leg"] in (0,1):
        action,meta = library()
        rows = [evaluate(action,n,case["leg"]) for n in sizes]
    else:
        raise ValueError("mode")
    doc = dict(schema="so3-norm/1",case=case,label=label,meta=meta,rows=rows)
    with (out/"result.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(doc,sort_keys=True,allow_nan=False)+"\n")
