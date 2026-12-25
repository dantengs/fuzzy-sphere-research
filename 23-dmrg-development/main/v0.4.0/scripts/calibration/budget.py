"""Post-run diagnostics. Neither the search nor the cold confirmation imports this file.

Run on an extracted calibration archive. Recheck the locked proposal before opening
reference data. Report signed energy contributions at identical g; never correct
the reported DMRG result with these ED-derived diagnostics.
"""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"v0.3.0"))
from match import digest, interpolate, need, summary
from resources import validate_archive, write_csv

LABELS = ("vacuum", "current", "stress", "S")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def replay(raw):
    validate_archive(raw)
    p, c = [read(raw/file) for file in ("proposal.json", "confirmation.json")]
    for data in (p, c):
        for name, sha in data["files"].items():
            path = Path(__file__).with_name(name) if name == "match.py" else raw/name
            need(digest(path) == sha, f"changed {name}")
    need(digest(raw/"proposal.json") == (raw/"root.sha256").read_text().split()[0],
         "changed candidate")
    fit = interpolate(p["final"]["rows"])
    need(abs(fit["root"]-p["root"]) < 2e-13 and p["root"] == c["final"]["g"],
         "inconsistent interpolation or confirmation")
    return p, c


def contributions(name, dm, ref):
    """Exact difference of two ratios; retain the common-vacuum term explicitly."""
    need(dm["g"] == ref["g"], "must compare at the same g")
    diff = [dm["energy"][k]-ref["energy"][k] for k in LABELS]
    d = dm["gap_J"]
    s, r = ref["Delta_S"], ref["R"]
    rows = []
    for obs, weights in (
        ("F", (1., -3., 2., 0.)),
        ("R", ((1+r)/d, -(3+r)/d, 2/d, 0.)),
        ("Delta_S", ((s-2)/d, -s/d, 0., 2/d)),
    ):
        terms = [e*w for e,w in zip(diff,weights)]
        error, l1 = dm[obs]-ref[obs], sum(map(abs,terms))
        need(abs(sum(terms)-error) < 2e-13, "inconsistent error decomposition")
        rows.append(dict(point=name, g=dm["g"], observable=obs, **dict(zip(LABELS,terms)),
                         signed_error=error, sum_abs=l1))
    return rows


def root_budget(dm_ends, ed_ends, exact_root):
    """Replace the endpoint slopes first, then the values. The split is order-dependent."""
    need([x["g"] for x in dm_ends] == [x["g"] for x in ed_ends], "inconsistent endpoints")
    mixed = [dict(x,dF=y["dF"]) for x,y in zip(dm_ends,ed_ends)]
    dm, hybrid, ed = [interpolate(a) for a in (dm_ends, mixed, ed_ends)]
    dslope = dm["root"]-hybrid["root"]
    denergy = hybrid["root"]-ed["root"]
    dref = ed["root"]-exact_root
    total = dm["root"]-exact_root
    need(abs(dslope+denergy+dref-total) < 2e-15, "inconsistent root split")
    return dict(g_dm=dm["root"], g_dm_secant=dm["secant"], g_dm_energy_ed_slope=hybrid["root"],
                g_ed_hermite=ed["root"], g_ed_measured=exact_root, slope_change=dslope,
                energy_change=denergy, interpolation_and_reference_residual=dref, total=total)


def main(folder, out):
    n6 = folder.name == "calibration_n6"
    raw = folder/("raw" if n6 else "dmrg")
    p,c = replay(raw)
    need(c["N"] == p["N"] == (6 if n6 else 10), "archive size")
    out.mkdir(exist_ok=True,parents=True)
    if n6:
        data = read(raw/"reference-check.json")
        ref = summary(data["root_DM"], [data["E_ED"][k] for k in LABELS], [0.]*4)
        need(abs(ref["Delta_S"]-data["delta_S_ED_same_g"]) < 1e-13, "N6 scalar mismatch")
        rows = contributions("confirm", c["final"], ref)
    else:
        validate_archive(folder/"reference")
        data = read(raw/"comparison.json")
        for name, sha in data["hashes"].items():
            ref = Path(name).parts
            file = folder/"reference"/Path(*ref[2:]) if ref[0] == ".." else raw/name
            need(digest(file) == sha, f"changed reference {name}")
        ed = {row["g"]:row for row in data["ED_points"]}
        ends = p["final"]["rows"]
        points = dict(zip(("lo","hi"),ends),confirm=c["final"],wider=c["wider"])
        rows = [entry for k,x in points.items() for entry in contributions(k,x,ed[x["g"]])]
        detail = root_budget(ends, [ed[x["g"]] for x in ends], data["ED_star"]["g"])
        need(abs(detail["total"]-data["d_g"]) < 2e-13, "N10 root mismatch")
        with (out/"root_budget.json").open("x", newline="\n") as fd:
            json.dump(detail,fd,allow_nan=False,indent=2)
            fd.write("\n")
    write_csv(out/"contributions.csv", rows)
    print("Checked",p["N"],p["root"],"cold R",c["final"]["R"],len(rows),"decompositions")


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    main(folder, Path(sys.argv[2]) if len(sys.argv)>2 else folder)
