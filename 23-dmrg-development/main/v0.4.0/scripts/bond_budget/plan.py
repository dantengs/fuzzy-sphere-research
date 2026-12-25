"""Offline capacity scenario for three independent 32-core workers, not a submitter."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from cost_projection import ROLES,RETURNS,anchor,estimate,need,reserve


def plan(n,caps,counts,limits):
    need(type(n) is int and 14<=n<=20 and len(caps)==len(counts)==len(limits)==3 and
         all(type(z) is int and z>0 for vector in (caps,counts,limits) for z in vector),
         "expected N=14..20 and three positive integers per vector")
    models={x["role"]:x for x in anchor()}
    workers={}
    for role,m,count,limit in zip(ROLES,caps,counts,limits):
        h,u=estimate(n,m,models[role])
        workers[role]=dict(M=m,returns=count,return_h=h,worker_h=h*count,peak_gib=u,
                           reserve_gib=reserve(u),budget_gib=limit,over_budget=reserve(u)>limit)
    serial=sum(q["worker_h"] for q in workers.values())
    return dict(N=n,model_only=True,physical_cores_per_worker=32,workers=workers,
                parallel_h_if_independent=max(q["worker_h"] for q in workers.values()),
                serial_h=serial,core_h=32*serial,
                max_peak_gib=max(q["peak_gib"] for q in workers.values()),
                sum_reservations_gib=sum(q["reserve_gib"] for q in workers.values()),
                over_budget=[k for k,v in workers.items() if v["over_budget"]])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("N",type=int)
    for arg,default in (("caps",None),("returns",[RETURNS[k] for k in ROLES]),("budgets",None)):
        ap.add_argument("--"+arg,nargs=3,type=int,metavar=("PAIR","J","T"),
                        default=default,required=default is None,
                        help="per worker in the given order, budgets in GiB")
    a=ap.parse_args()
    print(json.dumps(plan(a.N,a.caps,a.returns,a.budgets),indent=2,allow_nan=False))
