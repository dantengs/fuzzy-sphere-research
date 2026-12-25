"""Translate T-only differences at a fixed g into DMRG matching diagnostics."""
import argparse
import json
import sys

from design import G,HERE,METHODS,digest,need,read
from review import BASE,PROOFS,REFS,compare_repeats,review


# Only the scalar formula in the original calibration analysis is needed.
sys.path[:0] = [str(HERE.parent/"calibration"),str(HERE.parents[2]/"v0.3.0")]
sys.modules["fsdmrg.ed"] = None
from match import summary


def contribution(record):
    n = record["revision"]["N"]
    need(all(record["tests"].values()),"unqualified transfer")
    out = dict(job=record["job"],N=n,g=G[n],receipt_sha256=record["receipt_sha256"])
    cross = record["spin_minus_ab"]
    out.update(spin_minus_ab_F=2*cross["E"],spin_minus_ab_dF=2*cross["slope"])
    if n not in REFS:
        return out
    root = (BASE/REFS[n]).parent
    saved = {}
    for role in ("pair","current","stress"):
        path = root/(role+".json")
        r = read(path)
        need(r["passed"] and r["g"]==G[n] and r["role"]==role and r["N"]==n,"wrong g or role")
        saved[role] = dict(job=r["job"],sha256=digest(path),energy=r["energy"],slope=r["slope"])
    need(record["reference"]["sha256"]==saved["stress"]["sha256"],"mixed stress data")
    out["held_fixed"] = saved
    def ordered(field,t):
        vacuum,s = saved["pair"][field]
        return [vacuum,saved["current"][field][0],t,s]
    def point(t,dt):
        q = summary(G[n],ordered("energy",t),ordered("slope",dt))
        return {k:q[k] for k in ("F","dF","R","Delta_S","dDelta_S","Delta_T")}
    ref = point(saved["stress"]["energy"][0],saved["stress"]["slope"][0])
    need(abs(ref["dF"])>1e-8,"ill-conditioned reference tangent")
    out["original"] = ref
    for k in METHODS:
        row = record[k]["rounds"][-1]
        q = point(row["E"],row["slope"])
        need(q["Delta_S"]==ref["Delta_S"],"another channel changed")
        df = q["F"]-ref["F"]
        need(abs(df-2*record["reference_delta"][k]["E"])<1e-12,"wrong T coefficient")
        out[k] = dict(**q,delta_F=df,linear_scale_g=-df/ref["dF"])
    need(abs(out["spin"]["F"]-out["ab"]["F"]-out["spin_minus_ab_F"])<1e-12 and
         abs(out["spin"]["dF"]-out["ab"]["dF"]-out["spin_minus_ab_dF"])<1e-12,
         "inconsistent fixed-point diagnostic")
    out["spin_minus_ab_g_scale"] = -out["spin_minus_ab_F"]/ref["dF"]
    # At fixed g the T state does not enter Delta_S. This term only estimates
    # the indirect response to moving a local matching zero.
    out["indirect_Delta_S_scale"] = out["spin_minus_ab_g_scale"]*ref["dDelta_S"]
    return out


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true",help="write a missing table or compare existing bytes")
    args = p.parse_args()
    rows = sorted((review(path) for path in PROOFS.glob("transfer*.tar.gz")),
                  key=lambda x:(x["revision"]["N"],int(x["job"])))
    compare_repeats(rows)
    result = [contribution(r) for r in rows]
    need(result,"missing receipts")
    for r in result:
        print(r["job"],"N",r["N"],"F difference",r["spin_minus_ab_F"],
              "g scale",r.get("spin_minus_ab_g_scale"))
    if args.write:
        path = PROOFS/"response.json"
        body = (json.dumps(result,indent=1,allow_nan=False)+"\n").encode()
        if not path.exists():
            with path.open("xb") as f:
                f.write(body)
        need(path.read_bytes()==body,"response changed")
