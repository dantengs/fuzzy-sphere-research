"""Validate ordered-spectrum coverage against the untouched pre-rotation levels.

Runs inside the authenticated reader. Never exports values or physical flags.
"""
from pathlib import Path
import json
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from proof import REMOTE, offline, verify
from campaign import ROOT, PARENT, PREFIX, d, git, require, digest


CHECK = r"""
from math import isfinite
raw, evidence = read_job(review,label)
assert sha(raw)==expected
audit = json.loads(raw)
assert audit["verified"] is True and audit["calibration"]==calibration
assert [r["n"] for r in audit["assessments"]]==audit["sizes"]==sizes
for obj in audit["assessments"]:
    ref = obj["reference"]
    levels = obj["pre_rotation"]
    replica = obj["replica"]
    rotated = [q["E"] for q in ref["modes"]]
    assert len(levels)==len(replica)==len(rotated)==(obj["basis"] if obj["basis"]<=1024 else 48)
    assert all(isfinite(x) for x in levels+replica+rotated)
    assert levels==sorted(levels) and replica==sorted(replica)
    def compare(edge):
        assert isfinite(edge)
        b = [v for v in replica if v<=edge]
        def one(a):
            values = [v for v in a if v<=edge]
            ok = (len(values)==len(b) and (len(b)<len(replica) or len(b)==obj["basis"]) and
                  all(abs(x-y)<1.e-7 for x,y in zip(values,b)))
            return [len(values),len(b)],ok
        before = one(levels)
        assert before==one(rotated)==one(sorted(rotated))
        return before
    final = obj["path"][-1]
    threshold = final["vacuum"]+max(final["s"] or 0.,final["j"],final["t"])+1.e-7
    counts,ok = compare(threshold)
    assert obj["coverage"]==counts and ok==("REPLICA_COVERAGE" not in obj["flags"])
    if "replica_covered" in obj["dipole"]:
        scalar = ref["modes"][ref["indices"]["S"][1]]["cluster"]
        chosen = min(ref["modes"][i]["cluster"] for i in ref["indices"]["L1"]
                     if ref["modes"][i]["cluster"]>scalar)
        boundary = max(q["E"] for q in ref["modes"] if q["cluster"]==chosen)+1.e-7
        assert obj["dipole"]["replica_covered"]==compare(boundary)[1]
print("ORDERED VERIFIED")
"""


def check(stage,live=True):
    plan = d.read(HERE/"plan.json")
    spec = plan["stages"][stage]
    require("source" in spec)
    label, = spec["jobs"]
    sizes = spec["jobs"][label]["cases"]["sizes"]
    path = HERE/"proofs"/(stage+".json")
    proof = d.read(path)
    require(proof["stage"]==stage and proof["verified"] is True)
    names = [path, HERE/"check_order.py"]
    if stage=="cs_check9":
        names.extend(HERE/p for p in ("proofs/quadrupoles.json","repeat_control.py",
                     "records/cs6.json","records/cs9.json","failures/cs_check6.json"))
    bound = {}
    for p in names:
        key = p.relative_to(ROOT).as_posix()
        require(p.read_bytes()==git("cat-file","blob","HEAD:"+key))
        bound[key] = digest(p.read_bytes())
    if live:
        verify(stage)
        review,_ = offline(stage)
        args = dict(review=review,label=label,expected=proof["jobs"][label]["sha256"],
                    sizes=sizes,calibration=proof["calibration"])
        source = ("".join(k+"="+repr(v)+"\n" for k,v in args.items())+
                  REMOTE.split("raw, evidence = {}, {}")[0]+CHECK)
        cmd = ("set -eu; cd "+review["directory"]+"; ulimit -c 0; ulimit -v 1572864; "
               "timeout 90s nice -n 19 /usr/bin/python3 -B -I -S -")
        data = subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],input=source.encode(),
                              timeout=110,capture_output=True,cwd=ROOT,check=True)
        require(data.stdout==b"ORDERED VERIFIED\n")
    record = dict(stage=stage,ordered_replay=True,sizes=sizes,sources=bound)
    receipt = HERE/"proofs"/("ordered_"+stage+".json")
    if live and not receipt.exists():
        d.write(receipt,record)
    require(d.read(receipt)==record)
    return receipt


if __name__=="__main__":
    try:
        check(sys.argv[1])
        print("ORDER REPLAY VERIFIED",sys.argv[1])
    except BaseException:
        sys.exit("ORDER CHECK BLOCKED")
