"""Publish one predeclared extension without feeding results to the solver."""
import json
from pathlib import Path
import re
import sys


if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"control"
F = HERE.parent/"filtered"
sys.path.insert(0,str(HERE))
from campaign import ROOT, SCRATCH, git
from proof import verify
from check_order import check as order
sys.path.insert(0,str(OLD))
import publish_control as base
from artifacts import bundle, canonical, csv_data, digest, need, source_hashes

need(Path(base.__file__).resolve()==OLD/"publish_control.py")
need(base.verify is verify and base.check_order is order)
need(base.read_block.__globals__["HERE"]==OLD)


# Same table layout as control/publish_control.py. This archive holds one N.
def tables(assessments,block):
    primary = [["N","neutral_basis","verified_low_modes","flags","depth2_matches","s","j","t",
               "DeltaS_J","DeltaS_T","scale_ratio","dipole_status","dipole_dimension",
               "dipole_weight","dipole_leakage","covered_reference","covered_replica"]]
    path = [["N","requested","actual_S","actual_J","actual_T","rank_S","rank_J","rank_T",
             "vacuum","s","j","t","DeltaS_J","DeltaS_T","scale_ratio"]]
    diag = [["N","sector","completed","stop","rank","closure","recomputed_closure",
             "max_projector_difference","residual","drift","max_abs_reference_error",
             "connected_weight","connected_norm","connected_weight_reference","replay_flags",
             "drift_from","drift_to"]]
    match = [["N","sector","index","actual_depth","control_rank","block_rank","control_root",
              "block_root","abs_difference","tolerance","consistent"]]
    for a in assessments:
        n = a["n"]
        base.validate(a)
        checks = base.same_depth(a,block[n])
        match.extend(checks)
        for i,row in enumerate(a["path"]):
            path.append([n,row["depth"],*[row["actual"][k] for k in base.SECTORS],
                         *[a["trial_paths"][k][i]["label_rank"] for k in base.SECTORS],
                         *[row[k] for k in ("vacuum","s","j","t","DS_J","DS_T","ratio")]])
        end = a["path"][-1]
        p = a["dipole"]
        primary.append([n,a["basis"],a["verified_low_modes"],"|".join(a["flags"]),
                        all(x[-1] for x in checks),*[end[k] for k in ("s","j","t","DS_J","DS_T","ratio")],
                        p["status"],p["dimension"],p.get("weight"),p.get("leakage_ratio"),*a["coverage"]])
        for k in base.SECTORS:
            info = a["termination"][k]
            alt = a["replay"][k]
            q = a["diagnostics"].get(k,{})
            diag.append([n,k,info["completed"],info["termination"],info["rank"],info["closure_residual"],
                         alt["closure"],max(alt["projector_differences"]),
                         *[q.get(key) for key in ("residual","drift","discrepancy","connected")],
                         a["connected"][k]["norm"],a["crosscheck"].get(k,{}).get("reference"),
                         "|".join(alt["flags"]),*(q.get("drift_depths") or [None,None])])
    need([len(x) for x in (primary,path,diag,match)]==[2,11,4,5])
    return {"dimensions.csv":csv_data(primary),"depths.csv":csv_data(path),
            "diagnostics.csv":csv_data(diag),"cross-space.csv":csv_data(match)},primary,diag


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch("extension[1-9][0-9]*",ticket))
    dest,receipt = SCRATCH/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    plan = json.loads((HERE/"plan.json").read_bytes())
    stage, = [k for k,v in plan["stages"].items() if "source" in v]
    main = plan["stages"][stage]["source"]
    paths = [HERE/name for name in ("plan.md","plan.json","campaign.py","check_order.py",
             "proof.py","bundle.py","large.py","prior.py","publish_extension.py")]
    paths += [F/k for k in ("plan.md","filters.py","ladder.py","control_replay.py",
                            "proofs/fl_check1.json","reviews/fl_check1.json")]
    paths += [OLD/k for k in ("plan.md","publish_control.py","tower.md","tower.py",
                              "control_worker.py","control_audit.py")]
    paths += [HERE.parent/k for k in ("artifacts.py","block1.json","study/check_edges.py")]
    paths += [ROOT/"so3_deep/validation"/k for k in ("neutral.py","independent.py","assess.py")]
    paths += [HERE/"records"/(k+".json") for k in (main,stage)]
    paths.append(order(stage,live=True))
    paths.extend(HERE/k/(stage+ext) for k,ext in (("proofs",".json"),("reviews",".md"),("reviews",".json")))
    sources = source_hashes(ROOT,git,paths)
    (key,text), = verify(stage,publish=True).items()
    raw = text.encode("ascii")
    proof = json.loads((HERE/"proofs"/(stage+".json")).read_bytes())
    need(digest(raw)==proof["jobs"][key]["sha256"])
    doc = json.loads(raw)
    rows = doc["assessments"]
    need(doc["verified"] is True and doc["sizes"]==[8]==[x["n"] for x in rows])
    need(digest(canonical(rows))==doc["calibration"]==proof["calibration"])
    groups = [dict(stage=stage,sizes=doc["sizes"],raw=key,calibration=doc["calibration"])]
    files,table,detail = tables(rows,base.read_block("block1"))
    files["raw/"+key+".json"] = raw
    files["quadrupoles.csv"] = base.quadrupoles(rows)
    files["tower.csv"] = csv_data(base.diagnostic_table(rows))
    files["tower.md"] = (OLD/"tower.md").read_bytes()
    files["plan.md"] = (HERE/"plan.md").read_bytes()
    files["baseline.md"] = (OLD/"plan.md").read_bytes()
    files["symmetry.md"] = (F/"plan.md").read_bytes()
    files["control.md"] = base.report(table,detail)
    files["README.md"] = ("# N = 8 的标量 S 定标核对\n\n"
        "详见[结果和物理定义](control.md)、[十个深度](depths.csv)、[两层空间一致性](cross-space.csv)、"
        "[所有标记](dimensions.csv)和[残差](diagnostics.csv)。\n\n"
        "本组是 2.0.0 之外的显式基底对照。使用解析种子，在每轮递推校正量子数。"
        "同一试探真空下，以守恒流和应力张量的候选间距分别定标。独立对照在试探态封存后参与核对。"
        "只有通过低态核对的数值才可用作相应的有限体系估计。一次有限球计算不能确定临界极限。\n\n"
        "追加规则见 [plan.md](plan.md)。继承的两份协议为 [baseline.md](baseline.md) 和 "
        "[symmetry.md](symmetry.md)。所有数值都来自本组归档，二层核对另读取已核验的 block1。"
        "标记与早期对照均保留。没有根据结果改选算符、标尺或深度。\n").encode()
    need(sources==source_hashes(ROOT,git,paths))
    value = bundle(dest,receipt,"Extra-shell.zip",sources,files,groups)
    print("EXTENSION VERIFIED",ticket,len(rows),value)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("EXTENSION REPORT BLOCKED")
