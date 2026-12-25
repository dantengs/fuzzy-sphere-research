"""Stage a frozen, independent cold start without any endpoint states or levels."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools/env_path"))
import cluster

BASE = "/work/example/dqcp_dmrg/confirm-warm-1224"
EXTRA = ["v0.4.0/scripts/"+f for f in (
    "spectral_control/decision.py","warm_spectrum/confirm.py",
    "warm_spectrum/stage_confirm.py","warm_spectrum/confirm.sbatch")]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag")
    p.add_argument("--sha")
    p.add_argument("--n",type=int,choices=cluster.SIZES)
    p.add_argument("--ladder",action="store_true",help="pair-only six-sweep crossed comparison")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--submit",action="store_true")
    mode.add_argument("--collect",metavar="JOBID")
    args=p.parse_args()
    if args.collect:
        cluster.submit.ROOT=BASE
        name="cold_ladder" if args.ladder else "warm_spectrum"
        cluster.collect.fetch(args.tag,args.collect,cluster.ROOT/"v0.4.0/results_cluster"/name,True)
    else:
        cluster.need(args.sha and args.n,"specify --sha and --n")
        args.order="ladder" if args.ladder else "cold"
        args.library=None
        args.edge=False
        cluster.stage(args,base=BASE,extra=EXTRA,confirmation=True)


if __name__=="__main__":
    main()
