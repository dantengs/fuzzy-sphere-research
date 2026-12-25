"""Input isolation for the restricted pole and explicit moment workers."""
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def sha(name):
    return sha256((HERE/name).read_bytes()).hexdigest()


def run(label,out):
    if not __debug__:
        raise RuntimeError("optimized worker")

    case = json.loads((HERE/"cases.json").read_bytes())
    sizes,keys = case["sizes"],case["sectors"]
    if not sizes or sorted(set(sizes))!=sizes or min(sizes)<3 or max(sizes)>12 or any(out.iterdir()):
        raise ValueError("case size or location")
    if len(keys)!=len(set(keys)) or not keys or not set(keys)<=set("SJT"):
        raise ValueError("sectors")
    if case["kind"]=="explicit":
        if set(case)!={"sizes","sectors","kind"} or max(sizes)>6:
            raise ValueError("explicit request")
        from explicit import calculate
        meta = {name:sha(name) for name in ("explicit.py","charges.py","neutral.py")}
    elif case["kind"]=="stream" and set(case)=={"sizes","sectors","kind","leg"} and case["leg"] in (0,1):
        if "popcnt" not in Path("/proc/cpuinfo").read_text(encoding="ascii").split():
            raise ArithmeticError("CPU lacks POPCNT")
        from spectrum import kernel
        build = json.loads((HERE/"native3.json").read_bytes())
        flags = ["-std=c++17","-O3","-Wall","-Wextra","-Werror","-mpopcnt","-ffp-contract=off",
                 "-fno-fast-math","-fPIC","-shared","-Wl,-z,now"]
        if (build["schema"]!="so3-native/1" or build["identical_builds"]!=2 or
            build["images"]!={"orbit.so":sha("orbit.so")} or build["compiler"]["flags"]!=flags or
            build["inputs"]!={"so3_deep/capped/orbit.cpp":sha("orbit.cpp")}):
            raise ArithmeticError("library binding")
        meta = {name:sha(name) for name in ("orbit.cpp","orbit.so","native3.json","spectrum.py")}
        def calculate(n,key):
            return kernel(n,key,case["leg"],HERE/"orbit.so",expected=build["images"]["orbit.so"])
    else:
        raise ValueError("mode")
    rows = [calculate(n,key) for n in sizes for key in keys]
    if [(r["n"],r["sector"]) for r in rows]!=[(n,k) for n in sizes for k in keys]:
        raise ArithmeticError("result coverage")
    result = dict(schema="so3-cap/1",case=case,label=label,meta=meta,rows=rows)
    with (out/"result.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(result,sort_keys=True,allow_nan=False)+"\n")
