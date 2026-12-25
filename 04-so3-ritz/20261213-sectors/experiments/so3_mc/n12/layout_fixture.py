"""Fixed simulated values for layout checks ONLY. No pilot data, algorithm or physics."""
from pathlib import Path
import sys
import copy
from itertools import combinations
import json
import hashlib
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import display_af
import display_direct
import render


def fixture():
    # Emphatic arbitrary dummy values. Exercise negative, rejected and absent rows.
    runs = {}
    ss = dict(value=-0.02441, se=0.00555, jack_bias=-0.0001)
    for j, k in enumerate(display_af.LABELS):
        windows = []
        for i in range(4):
            points = {channel:dict(amplitude=ss, sign=ss, flags=["LOW_SIGNAL"] if i else [],
                                   effective_groups=38, max_share=.08) for channel in display_af.NAMES}
            slopes = {}
            for n, channel in enumerate(("J","phi")):
                x = (-1)**j*(j+1)*(i+1)*.002
                v = dict(value=x, se=0.00012, jack_bias=2.3e-5)
                if j == 2 and channel == "J":
                    slopes[channel] = dict(estimate=None, flags=["CONCENTRATION","LOW_SIGNAL"])
                else:
                    slopes[channel] = dict(estimate=v, flags=["LARGE_JACK_BIAS"] if j==3 else [])
                    if not i:
                        slopes[channel]["interval"] = [x-.0004,x+.0004]
            windows.append(dict(primary=(i==0),points=points,slopes=slopes,left=.08*i,right=.08*(i+1)))
        runs[k]=dict(critical_t=10/3,windows=windows)
    decisions = dict(J=dict(status="unreportable", pairs=[], flags=["CONCENTRATION","LOW_SIGNAL","LARGE_JACK_BIAS"]),
                     phi=dict(status="not_resolved", pairs=[dict(a=a, b=b, difference=.002, se=.0001) for a,b in combinations(display_af.LABELS,2)],
                              flags=["NO_COMMON_SIGN","PAIR_DISAGREEMENT","LARGE_JACK_BIAS"]))
    estimates = {}
    for i, k in enumerate(display_direct.ORDER):
        v = copy.deepcopy(ss)
        v.update(status="TRIAL_ONLY",flags=[], value=(-1)**i*(1+i)*.002, se=.0005 if i<5 else 0.)
        w = copy.deepcopy(v)
        if i < 5:
            w["value"] += .0002
        if i == 1:
            w.update(status="MISSING", flags=["target/MISSING","target/RANK_LOSS"])
        estimates[k] = dict(dmain=v, drep=w, sampled=i<5, status=w["status"],flags=w["flags"])
    from display_checks import TABLES, KEYS, STRATA
    diagnostics = {}
    for j, job in enumerate(("dmain","drep")):
        tables, roots, sampled = {}, {}, {}
        for k in TABLES:
            depth = int(k[-1])
            available = not (job == "drep" and k == "J2")
            tables[k] = dict(depth=depth, full_rank=depth, minimum_rank=depth if available else 1,
                             missing_groups=[] if available else [4,8,21], invalid_groups=[],
                             flags=[] if available else ["RANK_LOSS"], available=available)
            roots[k] = []
            if available:
                for idx in range(depth):
                    negative = idx == 1 and j == 0
                    roots[k].append(dict(index=idx, residual2=dict(ss, value=-.2 if negative else .2),
                                         negative_full=negative, negative_groups=[3,21] if negative else [],
                                         minimum_deleted_residual2=-.3 if negative else .16,
                                         minimum_deleted_residual2_group=3,
                                         residual=None if negative else dict(ss, value=.45),
                                         flags=["NEGATIVE_RESIDUAL2"] if negative else []))
        for name in KEYS:
            sampled[name] = {}
            for tag in STRATA:
                p = dict(status="OBSERVED", flags=[], effective_groups=38,
                         max_group_share=.07, max_draw_share=.01, sign=.62)
                if tag == "2":
                    p = dict(status="STRUCTURAL_ZERO", flags=[])
                sampled[name][tag] = p
        separate = {k:[] for k in display_direct.ORDER}
        if not j:
            separate["T1"] = ["T/00/1/SAMPLED_CONCENTRATION"]
            sampled["T/00"]["1"].update(flags=["SAMPLED_CONCENTRATION"], max_group_share=.24)
        for name, item in estimates.items():
            point = item[job]
            point.update(supplemental_flags=separate[name])
            if not j and name in ("S2", "phi2"):
                point.update(status="UNRESOLVED",flags=["residual/NEGATIVE_RESIDUAL2"])
                item.update(status="UNRESOLVED",flags=[job+"/residual/NEGATIVE_RESIDUAL2"])
            if separate[name]:
                label = "supplemental/"+separate[name][0]+"/CONCENTRATION"
                point.update(status="UNRESOLVED",flags=[label])
                item.update(status="UNRESOLVED",flags=[job+"/"+label])
            item["evidence"] = dict(supplemental_pass=name != "T1",
                                    screened_stochastic_replication=item["sampled"] and item["status"]=="TRIAL_ONLY")
        diagnostics[job] = dict(tables=tables, roots=roots, sampled_portion=sampled,
                                constant_signed_deletions=[], constant_sign_deletions=["J/11"],
                                flags_by_estimate=separate, supplemental_flags=separate["T1"])
    return dict(synthetic=True, af=dict(runs=runs,decisions=decisions),
                direct=dict(primary=list(display_direct.ORDER[:5]), estimates=estimates, diagnostics=diagnostics))


def stress():
    """Artificial omissions and long flags. Never estimates of a physical quantity."""
    data = fixture()
    for run in data["af"]["runs"].values():
        first = run["windows"][0]
        for channel in ("J","phi"):
            p = first["points"][channel]
            p.update(sign=None, effective_groups=None, max_share=None,
                     flags=["ZERO_MODULUS","LOW_SIGNAL","NONPOSITIVE"])
            first["slopes"][channel] = dict(flags=p["flags"], estimate=None)
    for decision in data["af"]["decisions"].values():
        decision.update(status="unreportable", pairs=[], flags=["ZERO_MODULUS","LOW_SIGNAL","NONPOSITIVE"])
    direct = data["direct"]
    j = direct["estimates"]["J2"]
    j["flags"] = ["MISSING"]
    for job in ("dmain","drep"):
        d = direct["diagnostics"][job]
        d["tables"]["J2"].update(available=False, missing_groups=list(range(64)),
                                invalid_groups=list(range(3,64,2)), minimum_rank=0, flags=["RANK_LOSS"])
        d["roots"]["J2"] = []
        f = ["J2[0]/MISSING","J2[0]/RANK_LOSS"]
        j[job] = dict(status="MISSING",flags=f, supplemental_flags=[])
        j["flags"].extend(job+"/"+reason for reason in f)
        d["roots"]["phi2"][1].update(negative_full=False, negative_groups=list(range(6,62)),
                                    residual2=dict(value=.1, se=.01, jack_bias=.0002), residual=None,
                                    minimum_deleted_residual2=-.5, minimum_deleted_residual2_group=6,
                                    flags=["NEGATIVE_RESIDUAL2"])
        layer = d["sampled_portion"]["phi/12"]
        layer["1"] = dict(status="NO_OBSERVED_MASS", flags=["NO_SAMPLED_MASS"])
        layer["all"].update(flags=["SAMPLED_CONCENTRATION","SAMPLED_MASS_LOST_ON_DELETION"],
                            max_group_share=1., max_draw_share=.75, effective_groups=1.)
        d["constant_sign_deletions"] = list(d["sampled_portion"])
        tags = ["phi/12/"+key+"/"+flag for key in ("1","all") for flag in layer[key]["flags"]]
        d["flags_by_estimate"]["phi2"] = tags
        d["supplemental_flags"] = d["supplemental_flags"]+tags
        pair = direct["estimates"]["phi2"]
        flags = ["supplemental/"+tag+("/CONCENTRATION" if tag.endswith("CONCENTRATION") else "/NO_MASS")
                 for tag in tags]+["phi2[1]/NEGATIVE_RESIDUAL2"]
        pair[job].update(flags=flags, supplemental_flags=tags, status="UNRESOLVED")
        pair.update(flags=sorted(set(pair["flags"]) | {job+"/"+x for x in flags}),
                    evidence=dict(supplemental_pass=False,screened_stochastic_replication=False),
                    status="UNRESOLVED")
    direct["estimates"]["vac2"].update(status="UNRESOLVED",flags=["REPLICA_DISCREPANCY"])
    return data


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if sys.argv[2:] in (["--strict-fixture"], ["--strict-no-pairs"]):
        from production_fixture import build
        data = build(omit=sys.argv[2] == "--strict-no-pairs")
    elif sys.argv[2:] == ["--edge-cases"]:
        data = stress()
    elif not sys.argv[2:]:
        data = fixture()
    else:
        raise ValueError("unknown synthetic fixture")
    render.deliver(data, folder, "仅测试布局，数值全部为人为设置，不能用作物理证据。", synthetic=True)
    assert json.loads((folder/"signals.json").read_bytes()) == data
    proof = json.loads((folder/"checksums.json").read_bytes())
    assert proof["fixture"]
    assert set(proof["files"]) == {"signals.json", "residuals.csv", "screens.csv", "variational.csv", "slopes.csv", "signals.pdf",
                                  "amplitudes.csv", "amplitudes.png",
                                  "index.html", "overview.png", "variational.png"}
    for k, h in proof["files"].items():
        assert hashlib.sha256((folder/k).read_bytes()).hexdigest() == h
    print("SYNTHETIC LAYOUT COMPLETE")
