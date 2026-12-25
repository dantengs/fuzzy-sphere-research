"""Deploy the checked production adapter with a fixed parent, native library and source."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools/env_path"))
import cluster

BASE="/work/example/dqcp_dmrg/verified-step-1224"
NODE="example-node-384-1"
LIB="d8fd49aed1650cf7097dfad38bc5d46fd21c1f60127f2f574ae86cb335b28423"
EXTRA=["v0.4.0/scripts/"+k for k in (
    "cal14/advance.py","cal14/warm_schedule.py","spectral_control/decision.py",
    "verified_step/stage.py","verified_step/runner.py","verified_step/run.sh",
    "verified_step/anchors.json","verified_step/PLAN.md")]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag")
    p.add_argument("--n",type=int,choices=cluster.SIZES)
    p.add_argument("--sha")
    flags=p.add_mutually_exclusive_group()
    flags.add_argument("--submit",action="store_true")
    flags.add_argument("--collect")
    args=p.parse_args()
    if args.collect:
        cluster.submit.ROOT=BASE
        cluster.collect.fetch(args.tag,args.collect,cluster.ROOT/"v0.4.0/results_cluster/verified_step",True)
    else:
        cluster.need(args.n and args.sha,"N and full SHA required")
        args.build="build01"
        args.node=NODE
        args.order="verified_step"
        args.library=LIB
        args.edge=False
        cluster.stage(args,base=BASE,extra=EXTRA)


if __name__=="__main__":
    main()
