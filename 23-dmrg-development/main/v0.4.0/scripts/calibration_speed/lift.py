"""Historical low/high-M transfer replay. Only the final comparison reads ED."""
import csv
from pathlib import Path
import sys

from predict import need, corrected_trial, shifted_secant, secant
from budget import digest, read
from compare import check_ref
from match import summary
from resources import write_csv

ROLES = ("vacuum","current","stress")


def receipts(root):
    files = {}
    for line in (root/"receipts.sha256").read_text().splitlines():
        h,p = line.split("  ",1)
        path = root/p
        need(path.resolve().is_relative_to(root.resolve()) and path not in files, "unsafe member")
        files[path] = h
    for path,h in files.items():
        need(digest(path)==h,f"changed source {path}")
    return files


def size6(base):
    """No slopes at intermediate M. Test interpolation at all caps, including inconclusive ones."""
    root = base/"coupling_n6"
    checked = receipts(root)
    data = {}
    for branch in ("left","right","confirm"):
        runs = []
        for role in ROLES:
            path = root/branch/role/"result.json"
            item = read(path)
            ident = item["identity"]
            need(path in checked and ident["point"]==branch and ident["target"]==role and
                 ident["config"]["N"]==6 and ident["per_block"]==2 and
                 len(item["records"])==17 and item["records"][-1]["final"],"bad N6 data")
            runs.append(item)
        g, = {r["identity"]["config"]["g"] for r in runs}
        table = {}
        # At each M the second of the two four-sweep batches is the observation.
        for batch,stages in enumerate(zip(*(r["records"] for r in runs))):
            if batch<16 and batch%2==0:
                continue
            m, = {r["M"] for r in stages}
            final, = {r["final"] for r in stages}
            if final:
                m = "final"
            q,j,t = [r["energies"][0] for r in stages]
            label = max(max(abs(s["L2"][0]-l),abs(s["C2"][0]-c))
                        for s,l,c in zip(stages,(0,2,6),(0,3,0)))
            table[m] = dict(g=g,F=2*(t-j)+(q-j),D=j-q,labels=label)
        data[branch] = table
    left,right,center = data.values()
    high = [a["final"] for a in (left,right)]
    baseline = secant(*high)
    results = []
    for m in sorted(k for k in left if k!="final"):
        low = [a[m] for a in (left,right)]
        ok = low[0]["F"]>0>low[1]["F"]
        for i in range(2):
            change = high[i]["F"]-low[i]["F"]
            other = high[1-i]["F"]-low[1-i]["F"]
            actual = center["final"]
            f_pred = center[m]["F"]+change
            valid = ok and (low[0]["F"]+change)>0>(low[1]["F"]+change)
            results.append(dict(N=6,M=m,anchor=high[i]["g"],signs=ok,
                max_label=max(a["labels"] for a in low),label_ok=max(a["labels"] for a in low)<.01,
                corrected_signs=valid,shift_F=change,heldout_F_error=change-other,
                center_R_error=(f_pred-actual["F"])/actual["D"],low_g=secant(*low) if ok else None,
                corrected_g=shifted_secant(low,high[i]) if valid else None,high_g=baseline))
    ed = read(root/"score.json")["ED_root"]
    for row in results:
        for tag in ("high","low","corrected"):
            g = row[tag+"_g"]
            row[tag+"_dg_ED"] = None if g is None else g-ed
    return results


def size10(base):
    root = base/"calibration_speed"/"points"
    receipts(root)
    full = root/"full"
    path = full/"proposal.json"
    p = read(path)
    need(digest(path)==(full/"root.sha256").read_text().split()[0] and p["sign_stability"],
         "unlocked endpoints")
    for member,h in p["files"].items():
        file = Path(__file__).resolve().parents[1]/"calibration"/member if member=="match.py" else full/member
        need(digest(file)==h, f"input mismatch {member}")
    low, high = [p[k]["rows"] for k in ("early","final")]
    for pair in (low,high):
        for row in pair:
            states = [*ROLES,"S"]
            rec = summary(row["g"],*[ [row[key][s] for s in states] for key in ("energy","slope")])
            need(max(abs(rec[k]-row[k]) for k in ("F","R","dF","Delta_S"))<1e-12, "bad observable")
    point = base/"response_table"/"tangents.csv"
    need(point in receipts(point.parent),"unverified historical data")
    with point.open() as f:
        old = list(csv.DictReader(f))
    need([x["point"] for x in old]==["early","final"],"wrong table")
    center = [summary(.9437,*[[float(r[p+k]) for k in ("E0","EJ","ET","ES")] for p in ("","d")])
              for r in old]
    estimates = []
    for i,h in enumerate(high):
        for affine in (False,True):
            pred = corrected_trial(low,h,affine)
            test = high[1-i]
            d = pred["predicted_endpoints"][1-i]["F"]-test["F"]
            delta = pred["shift_F"]+pred["shift_dF"]*(center[0]["g"]-h["g"])
            c = center[0]["F"]+delta-center[1]["F"]
            estimates.append(dict(N=10,M=4000,anchor=h["g"],affine=affine,
                shift_F=pred["shift_F"],shift_dF=pred["shift_dF"],heldout_F_error=d,
                heldout_R_equiv=d/test["gap_J"],center_R_equiv=c/center[1]["gap_J"],
                low_g=pred["low_g"],corrected_g=pred["trial_g"],high_g=p["root"],
                corrected_minus_full=pred["trial_g"]-p["root"]))
    m,ref = check_ref(root/"ed"/"reference.toml",10,"tune")
    for row in estimates:
        for tag in ("high","low","corrected"):
            row[tag+"_dg_ED"] = row[tag+"_g"]-m["g"]
    return estimates


def main(base,out):
    out.mkdir(exist_ok=True,parents=True)
    for size,compute in ((6,size6),(10,size10)):
        rows = compute(base)
        write_csv(out/f"lift{size}.csv",rows)
        print(size, len(rows), "endpoint tests")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
