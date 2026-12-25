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
    family=parser.add_mutually_exclusive_group()
    family.add_argument("--tolerances",action="store_true",help="compare first-round tolerances")
    family.add_argument("--combined",action="store_true",help="native transfer and relaxed first return")
    family.add_argument("--support",dest="policy",action="store_const",const="c",
                        help="skip residual enrichment on the first return")
    family.add_argument("--outbound",dest="policy",action="store_const",const="d",
                        help="restrict only the first outbound sweep")
    family.add_argument("--partial",dest="policy",action="store_const",const="e",
                        help="quarter the enrichment budget on the first return")
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--submit",action="store_true")
    action.add_argument("--collect",metavar="JOBID")
    args=parser.parse_args()
    name="pair_tolerance" if args.tolerances else "pair_transfer"
    base=anchor.BASE.replace("pair-transfer","pair-tolerance") if args.tolerances else anchor.BASE
    if args.policy:
        name,base="pair_support",anchor.SUPPORT_BASE
        args.node=anchor.NODES[args.policy]
    if args.combined:
        name,base="pair_combined",anchor.COMBINED_BASE
        args.node=anchor.COMBINED_NODE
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
        if args.policy:
            args.order,proof=anchor.support_inputs(args.n,args.policy)
            extras.extend(proof)
        if args.combined:
            args.order,proof=anchor.combined_inputs(args.n)
            extras.extend(proof)
        cluster.stage(args,base=base,extra=extras,transfer=True)
