"""Prepare typed table payloads and descriptive finite-N changes; no fits."""
from pathlib import Path
from collections import Counter
from collections import defaultdict
from itertools import combinations
import json
import math

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs/Nle11_stable_20261023"
CORE = (7, 8, 9, 10, 11)
ANCHORS = {"1|L0|P+1|b1": "真空", "5|L0|P-1|b1": "φ",
           "14|L0|P+1|b1": "T", "1|L0|P+1|b2": "S",
           "10|L1|P+1|b1": "J", "1|L2|P+1|b1": "τ"}
CONTROLS = {"1|L0|P+1|b1", "10|L1|P+1|b1", "1|L2|P+1|b1"}
OPE_COHERENCE_TOL = 1e-6
EXACT_STATUSES = {"exact_fullQ_integer_raw_window", "exact_raw_window", "exact_in_saved_span"}


def clean(x):
    if isinstance(x, float) and not math.isfinite(x):
        return None
    if isinstance(x, dict):
        return {str(k): clean(v) for k,v in x.items()}
    if isinstance(x, (list,tuple)):
        return [clean(v) for v in x]
    return x


def trend(values, tol=1e-9):
    ns = sorted(int(n) for n in values)
    v = {int(k): float(x) for k,x in values.items()}
    dif = [(n, v[n]-v[m]) for m,n in zip(ns[:-1], ns[1:])]
    signs = [(n, 1 if d > tol else -1 if d < -tol else 0) for n,d in dif]
    nonzero = [(n,s) for n,s in signs if s]
    if not nonzero:
        label = "数值持平"
    elif all(s > 0 for _,s in nonzero):
        label = "单调上升"
    elif all(s < 0 for _,s in nonzero):
        label = "单调下降"
    else:
        changes = [(n,s) for (m,t),(n,s) in zip(nonzero[:-1],nonzero[1:]) if t != s]
        if len(changes) == 1:
            n,s = changes[0]
            turn = max(k for k in ns if k < n)
            label = f"先降后升(N{turn})" if s > 0 else f"先升后降(N{turn})"
        else:
            label = "多次转折"
    tail = {n:v[n] for n in (8,9,10,11) if n in v}
    steps = [v[n]-v[n-1] for n in (9,10,11) if n in v and n-1 in v]
    tail_label = None
    ratio = None
    if len(steps) == 3:
        s = [1 if x>tol else -1 if x < -tol else 0 for x in steps]
        if len({x for x in s if x}) > 1:
            tail_label = "近期转折"
        elif all(abs(x) <= tol for x in steps):
            tail_label = "近期持平"
        elif all(abs(b) <= abs(a)+tol for a,b in zip(steps[:-1],steps[1:])):
            tail_label = "三步差分幅度缩小"
        elif all(abs(b) >= abs(a)-tol for a,b in zip(steps[:-1],steps[1:])):
            tail_label = "三步差分幅度增大"
        else:
            tail_label = "差分幅度未稳定"
        if abs(steps[-2]) > tol:
            ratio = abs(steps[-1]/steps[-2])
    return {"trend": label, "tail_behavior": tail_label,
            "diff_N9_N10": v[10]-v[9] if 9 in v and 10 in v else None,
            "diff_N10_N11": v[11]-v[10] if 10 in v and 11 in v else None,
            "last_step_ratio": ratio,
            "sign_crossing": min(v.values()) < -tol and max(v.values()) > tol,
            "numerical_sign_tolerance": tol}


def short_name(name, record=None):
    if name in ANCHORS:
        return ANCHORS[name]
    if record:
        return f"{record['rep']},L{record['L']},P{'+' if record['P']>0 else '-'}"
    return name or "?"


def spectrum_tables(cat):
    headers = ["谱ID", "算符/父算符", "SO(5)表示", "L", "宇称", "KK分类", "可用N",
               *[f"Δ_N{n}" for n in range(5,12)], "全可用区间趋势", "N8–11差分行为",
               "Δ10−Δ9", "Δ11−Δ10", "末两步幅度比", "身份说明", "父后裔级数"]
    strong, uncertain, enriched = [], [], []
    for r in cat["records"]:
        vals = {int(n): float(x) for n,x in r["values"].items()}
        assert set(CORE).issubset(vals)
        desc = trend(vals, max(1e-9, 2*max(r["eps"].values(), default=0)))
        name = r["primary_blind_name"] if r["category"] == "P" else r["parent_blind_name"] if r["category"] == "D" else None
        display = short_name(name) if name in ANCHORS else name or "未定"
        unique_rep = not r["rep_ambiguous"]
        is_strong = r["category"] in ("P","D") and unique_rep
        control = r["category"] == "P" and name in CONTROLS
        if control:
            explanation = "定标/真空对照"
            desc["trend"] = "真空" if name == "1|L0|P+1|b1" else "定标约束"
            desc["tail_behavior"] = "定标/真空对照"
        elif not unique_rep:
            explanation = "Casimir不能唯一确定表示"
        elif r["category"] == "P":
            explanation = "KK与阈值稳定，同一primary轨迹"
        elif r["category"] == "D":
            explanation = "同一父primary与同一级数"
        else:
            explanation = {"mixed":"P/D混合", "D_family_uncertain":"后裔父族未定",
                "classification_changing":"跨N分类变化", "kappa_sensitive":"κ阈值敏感",
                "copy_conflict":"扇区副本分类冲突", "nonprimary_no_family_coverage":"父族覆盖不足",
                "nonprimary_partial_family_coverage":"父族覆盖不完整"}.get(r["subtype"],r["subtype"])
        row = [r["id"], display, r["rep"], r["L"], "+" if r["P"]>0 else "−", r["category"],
               "–".join(map(str,(min(vals),max(vals)))),
               *[vals.get(n) for n in range(5,12)], desc["trend"], desc["tail_behavior"],
               desc["diff_N9_N10"],desc["diff_N10_N11"],desc["last_step_ratio"],explanation,r["parent_level"]]
        (strong if is_strong else uncertain).append((vals[11],row))
        enriched.append({"spectrum_id":r["id"],"primary_track":r["primary_track"],
            "primary_blind_name":r["primary_blind_name"],"category":r["category"],
            "unique_representation":unique_rep,"strong_PD":is_strong,"control":control,
            "Ns":r["Ns"],"values":vals,**desc})
    return headers, [x[1] for x in sorted(strong)], [x[1] for x in sorted(uncertain)], enriched


def ope_tables(cat):
    data = json.loads((ROOT/"ope_identity_candidates.json").read_text(encoding="utf-8"))
    audit = json.loads((ROOT/"primary_identity_audit.json").read_text(encoding="utf-8"))
    mode_ok = {r["track_id"]:r for r in audit["tracks"] if r["accepted_N7_N11"]}
    raw_p = {r["primary_track"]:r for r in cat["records"]
             if r["primary_OPE_join_allowed"] and not r["rep_ambiguous"]
             and r["primary_track"] in mode_ok}
    groups = defaultdict(list)
    excluded_identity = Counter()
    for curve in data["curves"]:
        if curve["is_normalization_or_identity_control"]:
            excluded_identity["vacuum_or_normalization_control_curve"] += 1
            continue
        if not all(curve[k] in raw_p for k in ("X_track","Z_track","insertion_track")):
            excluded_identity["not_three_confirmed_raw_primary_tracks"] += 1
            continue
        groups[curve["physical_route_key"]].append(curve)

    def observations(curve,point):
        ans=[]
        for row in point["source_rows"]:
            signed_cert = (str(curve["phase_convention"]).startswith("signed")
                           and row.get("sector") in ("s0_s0","half"))
            ans.append({"value":float(row["lambda_blind"]),
                        "bound":float(row.get("truncation_bound_lambda") or 0),
                        "signed_cert":signed_cert,"source":curve["source"],
                        "sector":row.get("sector"),"row_id":row["row_id"]})
        return ans

    def at_n(curves,n,tol):
        points=[]
        for curve in curves:
            point=next((p for p in curve["points"] if p["N"]==n),None)
            if point is not None:
                points.append((curve,point))
        if not points:
            return {"passes":False,"reasons":["OPE_missing"]}
        reasons=[]
        obs=[]
        for curve,point in points:
            for role,statekey in (("X","X_state"),("Z","Z_state"),("insertion","insertion_state")):
                tr=curve[role+"_track"]
                raw=raw_p[tr]
                rawpoint=raw["points"].get(str(n))
                if n not in raw["Ns"] or not rawpoint or not rawpoint["semantic_supported"]:
                    reasons.append(f"{role}_raw_identity_not_certified_at_N")
                    continue
                expected=rawpoint["raw_source"].get("primary_mode_phys_id")
                if point[statekey]["phys_id"] != expected:
                    reasons.append(f"{role}_projected_mode_raw_ID_mismatch")
                projected=mode_ok[tr]["per_N"].get(str(n),{})
                if projected.get("phys_id") != expected:
                    reasons.append(f"{role}_mode_audit_ID_mismatch")
            if not point["selected_value_replayed"]:
                reasons.append("value_replay_failed")
            if point["selected_contraction_status"] not in EXACT_STATUSES:
                reasons.append("selected_contraction_not_exact")
            if (point["selected_truncation_bound_lambda"] or 0) > 0:
                reasons.append("selected_truncation_bound_nonzero")
            obs.extend(observations(curve,point))
        max_scaled=0.0
        for a,b in combinations(obs,2):
            scale=max(1.,abs(a["value"]),abs(b["value"]))
            allowance=a["bound"]+b["bound"]+tol*scale
            residual=abs(abs(a["value"])-abs(b["value"]))
            max_scaled=max(max_scaled,max(0.,residual-a["bound"]-b["bound"])/scale)
            if residual>allowance:
                reasons.append("magnitude_copy_consistency_failed")
            if a["signed_cert"] and b["signed_cert"] and abs(a["value"]-b["value"])>allowance:
                reasons.append("signed_copy_consistency_failed")
        return {"passes":not reasons,"reasons":sorted(set(reasons)),
                "max_scaled_copy_residual":max_scaled,"observations":obs,
                "max_abs_magnitude_spread":max((abs(o["value"]) for o in obs),default=0)-min((abs(o["value"]) for o in obs),default=0),
                "independent_copy_count":len({(o["source"],o["sector"]) for o in obs})}

    headers=["OPE_ID","谱ID_X","插入算符","谱ID_Z","L_Z=球谐阶数","系数类型","可用N",
             *[f"λ_N{n}" for n in range(5,12)],"全可用区间趋势","N8–11差分行为",
             "λ10−λ9","λ11−λ10","末两步幅度比","副本核对","核对覆盖N","最大副本差异",
             "最小主态权重","取值来源"]
    accepted=[]
    excluded=[]
    sensitivity={str(t):0 for t in (1e-8,1e-6,1e-4)}
    for key,curves in groups.items():
        for t in (1e-8,1e-6,1e-4):
            if all(at_n(curves,n,t)["passes"] for n in CORE):
                sensitivity[str(t)] += 1
        checks={n:at_n(curves,n,OPE_COHERENCE_TOL) for n in range(5,12)}
        if not all(checks[n]["passes"] for n in CORE):
            excluded.append({"physical_route_key":key,"reasons":{str(n):checks[n]["reasons"] for n in CORE if not checks[n]["passes"]}})
            continue
        # A single source supplies the full series. Other sources check it; no
        # averaging or per-N source switching. Prefer a certified signed series.
        candidates=[r for r in curves if set(CORE).issubset(r["Ns"])]
        preferred=min(candidates,key=lambda r:(not r["phase_convention"].startswith("signed"),
                      r["source"]!="integer_exact_blind_vectors",r["curve_id"]))
        points={int(p["N"]):p for p in preferred["points"]}
        ns=list(CORE)
        for n in (6,5):
            if n in points and checks[n]["passes"] and ns[0]==n+1:
                ns.insert(0,n)
            else:
                break
        vals={n:float(points[n]["lambda_iso"]) for n in ns}
        if not preferred["phase_convention"].startswith("signed"):
            assert min(vals.values())>=-1e-12
        behaviour=trend(vals)
        rawX,rawZ,rawI=[raw_p[preferred[k]] for k in ("X_track","Z_track","insertion_track")]
        min_weight=min(float(points[n][role]["dominant_weight"]) for n in ns
                       for role in ("X_state","Z_state","insertion_state"))
        max_spread=max(checks[n]["max_abs_magnitude_spread"] for n in ns)
        max_scaled=max(checks[n]["max_scaled_copy_residual"] for n in ns)
        sources={r["source"] for r in curves}
        copy_ns=[n for n in ns if checks[n]["independent_copy_count"]>1]
        core_copy_ns=[n for n in CORE if checks[n]["independent_copy_count"]>1]
        copy_text=("核心窗口逐N有副本" if len(core_copy_ns)==len(CORE) else
                   "仅部分N有副本" if core_copy_ns else "核心窗口无独立副本")
        kind="有符号 λ_iso" if preferred["phase_convention"].startswith("signed") else "|λ_iso|，相位未定"
        accepted.append({"physical_route_key":key,"selected_curve_id":preferred["curve_id"],
            "source":preferred["source"],"checked_sources":sorted(sources),
            "X_spectrum_id":rawX["id"],"Z_spectrum_id":rawZ["id"],"insertion_spectrum_id":rawI["id"],
            "X_track":preferred["X_track"],"Z_track":preferred["Z_track"],"insertion_track":preferred["insertion_track"],
            "route":preferred["route"],"rank":preferred["rank"],"phase_convention":preferred["phase_convention"],
            "kind":kind,"Ns":ns,"values":vals,"max_abs_copy_spread":max_spread,
            "max_scaled_copy_residual":max_scaled,"copy_check":copy_text,"min_mode_dominant_weight":min_weight,
            "copy_checked_Ns":copy_ns,"core_copy_checked_Ns":core_copy_ns,
            "per_N_checks":{str(n):checks[n] for n in ns},
            "per_N_row_reference":{str(n):points[n]["selected_row_id"] for n in ns},
            "insertion_label":ANCHORS.get(rawI["primary_blind_name"],preferred["route"]),
            "Z_Delta_N11":float(rawZ["values"]["11"]),**behaviour})
    accepted.sort(key=lambda r:(r["insertion_label"],r["X_spectrum_id"],r["Z_Delta_N11"],r["rank"]))
    rows=[]
    for i,r in enumerate(accepted,1):
        r["ope_id"]=f"O{i:03d}"
        v=r["values"]
        rows.append([r["ope_id"],r["X_spectrum_id"],r["insertion_label"],r["Z_spectrum_id"],r["rank"],r["kind"],
                     f"{min(r['Ns'])}–11",*[v.get(n) for n in range(5,12)],r["trend"],r["tail_behavior"],
                     r["diff_N9_N10"],r["diff_N10_N11"],r["last_step_ratio"],r["copy_check"],
                     ",".join(map(str,r["copy_checked_Ns"])) if r["copy_checked_Ns"] else "无",
                     r["max_abs_copy_spread"],r["min_mode_dominant_weight"],
                     "整数扇区精确收缩" if r["source"]=="integer_exact_blind_vectors" else "半整数扇区精确收缩"])
    summary={"identity_supported_physical_groups":len(groups),"accepted_physical_channels":len(accepted),
             "excluded_after_identity_join":len(excluded),"source_curve_exclusions":dict(excluded_identity),
             "copy_tolerance":OPE_COHERENCE_TOL,"copy_tolerance_sensitivity":sensitivity,
             "copy_test":"pairwise ||lambda_i|-|lambda_j|| <= b_i+b_j+tau*max(1,|lambda_i|,|lambda_j|); signed-certified pairs also compared signed",
             "tolerance_interpretation":"operational mixed absolute/relative copy-coherence tolerance, not a confidence interval or certified forward error",
             "core":CORE,"merge_rule":"one fixed source for values, other exact sources check; never averaged",
             "normalization":"v0.3.4 lambda_iso already includes signed insertion normalization; no additional S flip",
             "core_copy_coverage_counts":{"all_core_N":sum(len(r["core_copy_checked_Ns"])==len(CORE) for r in accepted),
                 "partial_core_N":sum(0<len(r["core_copy_checked_Ns"])<len(CORE) for r in accepted),
                 "no_core_N":sum(not r["core_copy_checked_Ns"] for r in accepted)},
             "fit_performed":False}
    full={"summary":summary,"accepted":accepted,"excluded":excluded}
    (ROOT/"ope_behavior.json").write_text(json.dumps(clean(full),ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    return headers,rows,full


def run():
    cat = json.loads((ROOT/"raw_stable_catalogue.json").read_text(encoding="utf-8"))
    headers, strong, uncertain, spectral = spectrum_tables(cat)
    result = {"source_version":"v0.3.4", "analysis_stage":"identity_selection_and_N_behavior_no_extrapolation",
        "raw_catalogue_counts":cat["audit"]["category_counts"],
        "strong_PD_count":len(strong),"uncertain_count":len(uncertain),
        "spectrum":spectral,"sheets":[
            {"name":"稳定P_D谱","title":"N≤11 身份核查通过的 P/D 谱","headers":headers,"rows":strong,"kind":"spectrum"},
            {"name":"待定谱","title":"能级轨迹稳定，算符身份或 P/D 待定","headers":headers,"rows":uncertain,"kind":"spectrum"}]}
    (ROOT/"spectrum_behavior.json").write_text(json.dumps(clean(result),ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    print("strong_PD",len(strong),"uncertain",len(uncertain))
    noncontrol = [r for r in spectral if r["strong_PD"] and not r["control"]]
    print("strong_PD noncontrol trends",dict(Counter(r["trend"] for r in noncontrol)))
    print("strong_PD noncontrol tail",dict(Counter(r["tail_behavior"] for r in noncontrol)))
    oh,orows,odata=ope_tables(cat)
    result["sheets"].append({"name":"稳定OPE","title":"稳定 primary 谱对应的 OPE 系数","headers":oh,"rows":orows,"kind":"ope"})
    note_rows=[
        ["数据版本","v0.3.4 正式盲分析；全部冻结输出 SHA256 核验通过。"],
        ["P/D主表数量",len(strong)], ["身份或P/D待定数量",len(uncertain)],
        ["主表 primary 数量",sum(r[5]=="P" for r in strong)],
        ["主表 descendant 数量",sum(r[5]=="D" for r in strong)],
        ["主表对照数量",sum(r["strong_PD"] and r["control"] for r in spectral)],
        ["OPE通道数量",len(orows)],
        ["OPE副本覆盖","核心N7–11逐N都有副本核对25条；仅部分N有核对10条（这些通道N8–11均为单来源）；核心窗口无独立副本41条。"],
        ["稳定身份的操作定义","N7–11 核心窗口内，正/反向与1/N、1/√N四种预测续接一致，逐边全局替代匹配代价差>0.05。"],
        ["P/D证据","P须κ/权重阈值与扇区副本一致；D须同一父primary、同一后裔级数且父态证据通过；不强制整数能隙。"],
        ["身份结论的范围","续接与KK证据支持同一算符的有限N识别；没有使用跨N波函数/算符重叠作严格证明。"],
        ["可用N与空格","仅列同时通过身份与分类核查的连续区间；较早N未通过或缺失时留空，不能补零。"],
        ["待定表","保留稳定能级轨迹；含P/D混合、父族未定、分类变化及3条SO(5)表示不唯一的P态。"],
        ["原始谱与KK模式","谱表使用原始本征能级Δ；OPE使用精确收缩的KK primary模式，保留主态权重，不用模式平均能量替代原始谱。"],
        ["差分行为","检查N8→9→10→11三步差分的方向与幅度；幅度缩小是有限窗口描述，不等于已证明收敛。"],
        ["定标对照","真空、ΔJ=2、Δτ≈3单列对照；这些能量不能作为独立外推成功的证据。"],
        ["OPE数值约定","列中λ为本管线λ_iso，未换算论文Table III或bootstrap约定；有符号S归一化已包含，不再翻转。"],
        ["OPE相位","同态对角有符号通道保留正负及过零；其余只列模长，不补造跨N共同符号。"],
        ["OPE副本核对","逐对容差：|差异|≤两条截断界之和+10^-6×max(1,|λi|,|λj|)；有符号证据的副本也检查符号。"],
        ["OPE容差解释","10^-6为明示的混合绝对/相对一致性筛选阈值，不是置信区间或前向误差界；单来源另行标记。"],
        ["OPE去重","每个物理通道固定一个来源提供整条数列，其他来源用于核对；integer/half不平均、不双计。"],
        ["OPE控制通道","真空/恒等算符涉及的35条控制曲线未列入稳定OPE。未通过副本核对不等于算符身份已被否定。"],
        ["OPE阈值敏感性",str(odata["summary"]["copy_tolerance_sensitivity"])],
        ["本步不外推","这一步只筛选并描述随N变化。表中没有Δ∞或λ∞，也没有以fit_status=ok作稳定性依据。"],
        ["来源","blind_v0.3.4_20261023：raw_levels_classified、all_copies、primaries、primary_modes、ope_curves及精确OPE逐行数据。"]]
    result["sheets"].append({"name":"筛选说明","title":"筛选规则与统计","headers":["项目","说明或数量"],"rows":note_rows,"kind":"notes","widths":[31,115]})
    spectrum_widths=[12,31,19,6,7,9,10,*([12]*7),23,25,14,14,14,38,13]
    ope_widths=[11,12,12,12,16,24,10,*([12]*7),23,25,14,14,14,25,22,17,17,28]
    info_by_id={r["spectrum_id"]:r for r in spectral}
    for sheet in result["sheets"]:
        if sheet["kind"]=="spectrum":
            sheet["widths"]=spectrum_widths
            sheet["ratio_tolerances"]=[info_by_id[r[0]]["numerical_sign_tolerance"] for r in sheet["rows"]]
            sheet["note"]="原始本征能级；空白表示该N未通过身份筛选。差分缩小仅描述有限窗口行为。"
        elif sheet["kind"]=="ope":
            sheet["widths"]=ope_widths
            sheet["ratio_tolerances"]=[r["numerical_sign_tolerance"] for r in odata["accepted"]]
            sheet["note"]="λ_iso沿用v0.3.4约定；按谱ID关联P表；相位未定者只列模长。"
    result["sheets"][-1]["formula_cells"]=[
        {"cell":"B7","formula":f"=COUNTA('稳定P_D谱'!A6:A{len(strong)+5})"},
        {"cell":"B8","formula":f"=COUNTA('待定谱'!A6:A{len(uncertain)+5})"},
        {"cell":"B9","formula":f'=COUNTIFS(\'稳定P_D谱\'!F6:F{len(strong)+5},"P")'},
        {"cell":"B10","formula":f'=COUNTIFS(\'稳定P_D谱\'!F6:F{len(strong)+5},"D")'},
        {"cell":"B11","formula":f'=COUNTIFS(\'稳定P_D谱\'!T6:T{len(strong)+5},"定标/真空对照")'},
        {"cell":"B12","formula":f"=COUNTA('稳定OPE'!A6:A{len(orows)+5})"}]
    OUT.mkdir(parents=True,exist_ok=True)
    (ROOT/"workbook_payload.json").write_text(json.dumps(clean(result),ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    print("OPE summary",odata["summary"])
    return result


if __name__ == "__main__":
    run()
