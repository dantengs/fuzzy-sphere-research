"""Independent replay on the compute node after both sets of receipts are locked."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check
from verify_all import verify_all, old_slots, compare, ritz, pack
from reference_precision import verify_precision
from math import fsum
from time import perf_counter


def verify_replay(report,mc,ed,trial):
    original = dict(mc)
    for name in tuple(original):
        if name.startswith("prior_all_"):
            original[name[6:]] = original[name]
    # Repeat the original audit including its failure. The original product is
    # never approved here. The new, independent precision audit below is mandatory.
    legacy = dict(report,max_abs={},max_over_tolerance={})
    try:
        verify_all(legacy,original,ed,trial)
    except ArithmeticError as exc:
        if exc.args!=("all_bias",):
            raise
        legacy["failed_check"]="all_bias"
    for key in ("all_ref","all_trial","all_interlacing","all_missing"):
        report[key]=legacy[key]
    report["archived_comparison"]=dict(failed=legacy.get("failed_check"),
            ratios=legacy["max_over_tolerance"])
    # Check all stored legacy moments and quantify propagation of binary64
    # eigensolution errors into the bias estimator. Never change the tolerance.
    blocks = [(mc[f"G{i}"],mc[f"K{i}"]) for i in range(7)]
    masks = [[mc[f"mask{i}"] for i in range(7)],
             [np.arange(len(pair[0][0])) for pair in blocks]]
    def old_rebuild(s):
        pairs = [(g[s].mean(axis=0), k[s].mean(axis=0)) for g,k in blocks]
        return np.concatenate([pack([ritz(g,k,mask[i]) for i,(g,k) in enumerate(pairs)])
                               for mask in masks])
    def bias(c,leave):
        m = len(leave)
        return np.array([fsum(col)*(m-1)/m for col in (leave-c).T])
    def ratio(x,y):
        return float(np.max(abs(x-y)/(2e-7*(1+abs(y)))))
    effects = []
    ids = np.arange(128)
    for j,s in enumerate((ids,ids[:64],ids[64:])):
        key = f"all_deleted{j}"
        m = len(s)
        co,do = original["all_value"][j],original[key]
        cn,dn = mc["all_value"][j],mc[key]
        ca = old_rebuild(s)
        da = np.stack([old_rebuild(s[s!=r]) for r in s])
        for label,c,d in (("producer",co,do),("checker",ca,da)):
            compare(report,label+" center"+str(j),c,cn)
            compare(report,label+" deleted"+str(j),d,dn)
            cov = ((m-1)/m)*(d-d.mean(axis=0)).T @ (d-d.mean(axis=0))
            compare(report,label+" cov"+str(j),cov,mc["all_cov"][j])
            compare(report,label+" se"+str(j),np.sqrt(np.diag(cov)),mc["all_se"][j])
        old_slots(report,"new_delete_legacy"+str(j),dn,report["widths"],mc[f"deleted{j}"])
        oldcov = np.cov(do,rowvar=False,ddof=0)*(m-1)
        compare(report,"archived cov"+str(j),original["all_cov"][j],oldcov)
        compare(report,"archived se"+str(j),original["all_se"][j],np.sqrt(np.diag(oldcov)))
        a = original["all_bias"][j]
        b = ca-(m*ca-(m-1)*da).mean(axis=0)
        precise = mc["all_bias"][j]
        compare(report,"archived bias algebra"+str(j),a,bias(co,do))
        compare(report,"checker bias algebra"+str(j),b,bias(ca,da))
        compare(report,"bias propagation"+str(j),a-b,bias(co-ca,do-da))
        effects.append(dict(producer_checker=ratio(a,b),
                            producer_new=ratio(a,precise),checker_new=ratio(b,precise)))
    report["archived_comparison"]["bias_ratios"] = effects
    old_slots(report,"new_legacy",mc["all_value"],report["widths"],mc["value"])
    start = perf_counter()
    verify_precision(report,mc)
    report["precision_audit_s"] = perf_counter()-start
    report["precision_mc_s"] = float(mc["refine_wall"])
    report["precision_mc_cpu"] = float(mc["refine_cpu"])


def main():
    # The archived checker reads this global when replaying the draws.
    check.SEEDS = (2067394126, 3797080694)
    status = check.main()
    if status:
        return status
    _, size, mc_path, ed_path, trial_path, output = sys.argv
    report = json.loads(Path(output).read_bytes())
    n = int(size)
    count = Counter((sum(k//2 for k in occ)-n*(n-1)//2, (-1)**sum(occ))
                    for occ in combinations(range(2*n), n))
    dims = [(l,x,count[l,x]-count[l+1,x]) for l in range(n*n//4+1) for x in (-1,1)]
    with np.load(mc_path) as mc, np.load(ed_path) as ed, np.load(trial_path) as trial, \
            np.errstate(invalid="raise", divide="raise", over="raise"):
        check.identical(ed, "dims_all", dims)
        verify_replay(report,mc,ed,trial)
    with open("verified.json","x") as f:
        json.dump(report,f,allow_nan=False,sort_keys=True)
    return 0


if __name__=="__main__":
    sys.exit(main())
