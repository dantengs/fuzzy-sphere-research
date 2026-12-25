"""Attribution of the verified cost and fixed-g response. No new DMRG solves."""
import argparse
import json
import math

from trial import PROOFS,audit
from policy import BASE,G,INDEX,MODES,ROLES,digest,need,read


def diagnostic(a,b):
    """At fixed vacuum a difference in F needs only J and T, also at N=8."""
    def contribution(k,field):
        return (-3 if k=="j" else 2)*(a[k][field]-b[k][field])
    values = {}
    for field,observable in (("E","F"),("slope","dF")):
        j,t = (contribution(k,field) for k in ROLES)
        values[observable] = dict(J=j,T=t,total=j+t,absolute_sum=abs(j)+abs(t))
    return values


def model(group,pilots):
    """One selected pilot gets a strict return and QR. Equal per-point costs are hypothetical."""
    need(type(pilots) is int and pilots>=1,"positive pilot count required")
    ratios = {}
    for mode in MODES:
        timing = group[mode]
        ratios[mode] = {k:(pilots-1)*timing["first"][k]+timing["total"][k]
                        for k in ("wall_s","cpu_s","reserved_core_h")}
    ratios["saving"] = 1-ratios["12"]["wall_s"]/ratios["22"]["wall_s"]
    return ratios


def first_material(group):
    """Solve the linear cost inequality for a hypothetical 20% pilot-program saving."""
    if model(group,1)["saving"]>=.20:
        return 1
    gain = .8*group["22"]["first"]["wall_s"]-group["12"]["first"]["wall_s"]
    if gain<=0:
        return None
    gap = group["12"]["total"]["wall_s"]-.8*group["22"]["total"]["wall_s"]
    k = 1+math.ceil(gap/gain)
    need(model(group,k)["saving"]>=.20-1e-12 and model(group,k-1)["saving"]<.20+1e-12,
         "wrong cost threshold")
    return k


def transport(record):
    """Post hoc check of reusing a fixed physical wavefunction, including the T penalty."""
    n = record["revision"]["N"]
    g = G[n]
    info = {}
    fixed,strict = {},{}
    for role in ROLES:
        a,b = (record["tracks"][role+mode]["rounds"] for mode in MODES)
        x = fixed[role] = a[0]["initial"]
        y = strict[role] = a[1]["final"]
        need(all(abs(x[k]-b[0]["initial"][k])<1e-8 for k in x),"unequal imported states")
        parent = read(INDEX)[str(n)][role]
        delta = {k:x[k]-y[k] for k in ("E","slope","L2","C2")}
        dg = g-parent["g"]
        aux = delta["E"]+ROLES[role][1]*delta["C2"]
        curvature = .5*dg*delta["slope"]
        info[role] = dict(g0=parent["g"],dg=dg,job=parent["job"],
                          online_parent_slope="slope" in parent["previous"],
                          fixed=x,strict=y,fixed_minus_strict=delta,auxiliary_difference=aux,
                          local_quadratic_estimate=curvature,
                          first_process_input_read_s=[a[0]["initial_s"],b[0]["initial_s"]])
    info["archived_j_slope"] = record["archived_j_slope"]
    info["effect"] = diagnostic(fixed,strict)
    if n==10:
        # Do not substitute this alternative T parent into any timed comparison.
        alt = {}
        for role,file,channel in (("j","response-10-1.json","current"),
                                  ("t","response-10-2.json","stress")):
            fp = BASE/"response_02"/file
            v = read(fp)
            cp = BASE/"n10_jt"/("N10-"+channel)/"checkpoints/generation_00000005"
            need(v["g"]==.9437 and v["N"]==10 and v["generation"]==5 and
                 v["fingerprint"]==digest(cp/"manifest.json")==(cp/"COMPLETE").read_text("ascii")
                 and v["name"]==channel and v["M"]==6000,"wrong alternate parent")
            alt[role] = dict(job=v["job"],g0=v["g"],E=v["energy"][0]+(g-v["g"])*v["slope"][0],
                             slope=v["slope"][0],source=fp.relative_to(BASE).as_posix(),sha256=digest(fp))
        against = {k:record["references"][k] for k in ROLES}
        info["prior_family"] = dict(alternate=alt,alternate_vs_reference=diagnostic(alt,against),
                                    measured_parent_vs_reference=diagnostic(fixed,against),
                                    measured_parent_vs_alternate=diagnostic(fixed,alt))
    if record["references"]:
        ref = record["points"]["22"]["strict_response"]
        f = ref["F"]+info["effect"]["F"]["total"]
        df = ref["dF"]+info["effect"]["dF"]["total"]
        need(abs(df)>1e-8 and abs(ref["dF"])>1e-8,"flat fixed-state tangent")
        info["with_frozen_pair"] = dict(F=f,dF=df,tangent_step_change=ref["F"]/ref["dF"]-f/df)
    return info


def explain(record):
    """Diagnose intermediate errors relative to the strict double-site control."""
    n = record["revision"]["N"]
    tracks = record["tracks"]
    basis = record["points"]
    def obs(mode,r):
        return {k:tracks[k+mode]["rounds"][r]["final"] for k in ROLES}
    ref = obs("22",1)
    out = dict(job=record["job"],g=G[n],N=n,receipt_sha256=record["receipt_sha256"])
    checks = {}
    for mode in MODES:
        for i,title in ((0,"first"),(1,"strict")):
            sample = obs(mode,i)
            delta = diagnostic(sample,ref)
            if record["references"]:
                value = basis[mode][title+"_response"]
                expected = basis["22"]["strict_response"]
                for k in ("F","dF"):
                    need(abs(value[k]-expected[k]-delta[k]["total"])<1e-12,"bad F decomposition")
                need(abs(value["dF"])>1e-8 and abs(expected["dF"])>1e-8,"flat tangent")
                delta["tangent_step_change"] = expected["F"]/expected["dF"]-value["F"]/value["dF"]
            checks[mode+"_"+title] = delta
    out["vs_strict_22"] = checks
    out["post_hoc_fixed_state"] = transport(record)
    for role in ROLES:
        a,b = [tracks[role+mode] for mode in MODES]
        first,second = a["rounds"][0],b["rounds"][0]
        delta = {phase:a[phase]["wall_s"]-b[phase]["wall_s"] for phase in ("first","strict","check")}
        net = sum(delta.values())
        need(abs(net-a["total"]["wall_s"]+b["total"]["wall_s"])<1e-8,"lost wall time")
        out[role] = dict(saving_s=delta,net_s=net,
                         first_dmrg_speedup=first["dmrg_s"]/second["dmrg_s"],
                         first_dmrg_only_ceiling=first["dmrg_s"]/a["total"]["wall_s"],
                         first_ndav=[first["local"]["Ndav"],second["local"]["Ndav"]],
                         actual_cpu_saving=1-b["total"]["cpu_s"]/a["total"]["cpu_s"])
    out["sum_first_dmrg_only_ceiling"] = sum(tracks[k+"22"]["rounds"][0]["dmrg_s"]
                for k in ROLES)/basis["22"]["total"]["wall_s"]
    out["hypothetical"] = dict(min_pilots_for_20pct=first_material(basis),
                               one_strict_and_qr_per_batch={str(k):model(basis,k) for k in (1,2,3,4,6,8)})
    need(abs(model(basis,1)["saving"]-record["ratios"]["total"]["saving"])<1e-12,
         "one-point estimate not equal to measured cost")
    return out


def fixed_pair(record):
    """Use the original calibration formula with both J and T varied, never rerun the pair."""
    import sys
    from policy import HERE,ROOT
    sys.path[:0] = [str(HERE.parent/"calibration"),str(ROOT/"v0.3.0")]
    sys.modules["fsdmrg.ed"] = None
    from match import summary
    need(record["references"],"no independent equal-g pair")
    ref = record["references"]["q"]
    path = BASE/ref["source"]
    need(digest(path)==ref["sha256"],"pair changed")
    pair = read(path)
    n = record["revision"]["N"]
    out = dict(N=n,g=G[n],job=record["job"],receipt_sha256=record["receipt_sha256"],
               pair=ref,points={})
    for mode in MODES:
        for name,idx in (("first",0),("strict",1)):
            j,t = (record["tracks"][role+mode]["rounds"][idx]["final"] for role in ROLES)
            def compose(kind,field):
                q,s = pair[kind]
                return [q,j[field],t[field],s]
            value = summary(G[n],compose("energy","E"),compose("slope","slope"))
            p = record["points"][mode][name+"_response"]
            need(abs(value["F"]-p["F"])<1e-12 and abs(value["dF"]-p["dF"])<1e-12,
                 "mismatch with original formula")
            out["points"][mode+"_"+name] = {key:value[key] for key in
                ("F","dF","Delta_S","dDelta_S","Delta_T","R","gap_J","gap_T")}
    base = out["points"]["22_strict"]
    for point in out["points"].values():
        point["delta_F"] = point["F"]-base["F"]
        point["direct_Delta_S_change"] = point["Delta_S"]-base["Delta_S"]
        point["local_g_scale"] = -point["delta_F"]/base["dF"]
        point["indirect_Delta_S_scale"] = point["local_g_scale"]*base["dDelta_S"]
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--match",action="store_true",help="also use original NumPy/SciPy summary")
    args = parser.parse_args()
    rows,pairs = [],[]
    for p in sorted(PROOFS.glob("*.tar.gz")):
        if p.name.endswith("-44786.tar.gz"):
            continue
        r = audit(p)
        x = explain(r)
        print(x["job"],x["N"],"first F differences",x["vs_strict_22"]["12_first"]["F"],
              "modeled count",x["hypothetical"]["min_pilots_for_20pct"])
        rows.append(x)
        if args.match and r["references"]:
            pairs.append(fixed_pair(r))
    if args.write:
        need({x["N"] for x in rows}==set(G),"missing size")
        for name,group in (("response",rows),("fixed_pair",pairs)):
            if not group:
                continue
            target = PROOFS/(name+".json")
            body = (json.dumps(sorted(group,key=lambda r:int(r["job"])),allow_nan=False,
                               indent=1,sort_keys=True)+"\n").encode()
            if not target.exists():
                with target.open("xb") as f:
                    f.write(body)
            need(target.read_bytes()==body,"different response report")
