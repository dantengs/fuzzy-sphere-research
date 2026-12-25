"""Submit one immutable warm-transfer comparison, or collect its receipts."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import anchor
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"env_path"))
import cluster


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("--sha")
    parser.add_argument("--n",type=int,choices=anchor.TASKS)
    parser.add_argument("--tolerances",action="store_true",help="compare first-round tolerances")
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--submit",action="store_true")
    action.add_argument("--collect",metavar="JOBID")
    args=parser.parse_args()
    name="pair_tolerance" if args.tolerances else "pair_transfer"
    base=anchor.BASE.replace("pair-transfer","pair-tolerance") if args.tolerances else anchor.BASE
    if args.collect:
        cluster.submit.ROOT=base
        cluster.collect.fetch(args.tag,args.collect,cluster.ROOT/"v0.4.0/results_cluster"/name,True)
    else:
        anchor.need(args.sha and args.n,"specify --sha and --n")
        args.order="abba" if args.n==10 else "ab"
        args.build="build01"
        args.library=anchor.LIB
        args.edge=False
        extras=anchor.files(args.n)
        if args.tolerances:
            args.order="axyyxa" if args.n==10 else "axy"
            extras.append(anchor.HERE+"TOLERANCE.md")
        cluster.stage(args,base=base,extra=extras,transfer=True)
