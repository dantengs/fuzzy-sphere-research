"""The two moment workers never receive any other job's data."""
import ctypes as ct
from hashlib import sha256
import json
from pathlib import Path


HERE=Path(__file__).resolve().parent


def pin(k):
    return sha256((HERE/k).read_bytes()).hexdigest()


def stream(n,leg,lib):
    import numpy as np
    from spectrum import sealed_library
    fun=sealed_library(HERE/"response.so",lib).contact_moments
    fun.argtypes=[ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_size_t,
                  ct.POINTER(ct.c_uint64),ct.c_size_t]
    fun.restype=ct.c_int
    b=8*((n-1)//2)
    names=("G","X","X2") if leg==0 else ("G","A","A2","AD")
    size=b+len(names)*b*b
    raw=(ct.c_double*(2*size))()
    stats=(ct.c_uint64*7)()
    if fun(n,leg,raw,len(raw),stats,len(stats)):
        raise ArithmeticError("contact kernel")
    values=np.ctypeslib.as_array(raw).reshape(2,size)
    assert np.isfinite(values).all() and stats[2]==np.finfo(np.longdouble).nmant+1>=64
    def decode(a):
        return dict(lengths=a[:b].tolist(),**dict(zip(names,a[b:].reshape(len(names),b,b).tolist())))
    return dict(n=n,leg=leg,counts=list(stats),library=lib,**decode(values[0]),tail=decode(values[1]))


def run(label,out):
    if not __debug__:
        raise RuntimeError("optimized interpreter")
    case=json.loads((HERE/"cases.json").read_bytes())
    sizes=case["sizes"]
    assert sizes==sorted(set(sizes)) and min(sizes)>=3 and max(sizes)<=12 and not any(out.iterdir())
    if case["kind"]=="explicit":
        assert set(case)=={"sizes","kind"} and max(sizes)<=6
        from small import calculate
        files=("small.py","explicit.py","charges.py","neutral.py")
        rows=[calculate(n) for n in sizes]
    else:
        assert set(case)=={"sizes","kind","leg"} and case["kind"]=="stream" and case["leg"] in (0,1)
        files=("response.cpp","orbit.cpp","spectrum.py","native1.json","response.so")
        build=json.loads((HERE/"native1.json").read_bytes())
        assert build["ticket"]=="native1" and build["schema"]=="so3-native/1" and build["identical_builds"]==2
        assert build["inputs"]=={"so3_deep/capped/orbit.cpp":pin("orbit.cpp"),
                                 "experiments/so3_deep/response/response.cpp":pin("response.cpp")}
        assert "popcnt" in Path("/proc/cpuinfo").read_text().split()
        assert build["images"]=={"response.so":pin("response.so")}
        rows=[stream(n,case["leg"],build["images"]["response.so"]) for n in sizes]
    assert [r["n"] for r in rows]==sizes
    payload=dict(label=label,case=case,schema="so3-response/1",meta={k:pin(k) for k in files},rows=rows)
    with (out/"result.json").open("x",encoding="ascii") as h:
        h.write(json.dumps(payload,sort_keys=True,allow_nan=False)+"\n")
