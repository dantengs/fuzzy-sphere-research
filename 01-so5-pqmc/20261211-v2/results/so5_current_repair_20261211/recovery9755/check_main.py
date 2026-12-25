"""Single-arm recovery receipt and diagnostic. Does not certify all three controls."""
import numpy as np
from dqcp_v2.current_reanalysis import analyze_manifest
from dqcp_v2.cluster_stage1_campaign import STAGE1_EXACT_ED
from finish import (HERE, POINT, SNAP, SHARDS, ALL, BASE, FIX, read, path, sha, index, check_file,
                    select367, require, write, config, verify_code)


def check():
    p = path(SNAP, "main")
    require(sha(p) == read(HERE / "dispatch.json")["frozen"]["main"], "changed snapshot")
    d = read(p)
    verify_code(d)
    data = index(d, p)
    require(ALL-set(data)=={367} and set(d["failed_chain_errors"])=={"367"}, "unexpected missing IDs")
    data[367], fixed, how = select367(d)
    require(set(data)==ALL, "incomplete collection")
    for cid, cp in data.items():
        check_file(cp,cid,d)
    with np.load(data[367]["path"],allow_pickle=False) as z:
        n = d["block_length"]*3
        require(z["series_current_J_by_lag"].shape == (1,n,len(d["plan"]["taus"])), "measurement count")
        for key in z.files:
            require(np.isfinite(z[key]).all(), "nonfinite field "+key)
        summary = {"id":367,"sha256":data[367]["sha256"],"count":n,
                   "sweeps":d["warmup"]+n*d["measure_every"],
                   "dd_promoted":int(z["dd_promoted_measurements"][0]),
                   "worst_condition_sweep":int(z["worst_max_condition_sweeps_including_warmup"][0])}
    out = HERE/"checks"/"recovered_main.json"
    rec = dict(config(d), completed_chain_ids=sorted(ALL), planned_chain_ids=sorted(ALL),
               failed_chain_errors={},status="COMPLETED_CURRENT_ARM",
               checkpoint_files=[data[i] for i in sorted(ALL)])
    if fixed:
        rec["source_sha256"]=dict(rec["source_sha256"],
                                  stabilization={"original":BASE,"rechecked":FIX,"ids":[367]})
    write(out, rec)
    a = analyze_manifest(out)
    require(a["completed"]==a["planned"]==1536 and a["status"]=="ANALYZED","incomplete analysis")
    fit = a["fits"]["current"]
    ref = STAGE1_EXACT_ED[(12,1.0)]["E_J"]
    receipt = {"role":"main_only_diagnostic","manifest_sha256":sha(out),"count":len(data),
               "selection":how,"recovered_chain":summary,"fit":fit,"ED":ref,
               "z":(fit["value"]-ref)/fit["se"] if fit.get("se") else None}
    write(HERE/"checks"/"main_receipt.json", receipt)
    print(receipt, flush=True)


if __name__=="__main__":
    check()
