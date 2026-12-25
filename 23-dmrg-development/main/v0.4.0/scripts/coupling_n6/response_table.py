"""Fixed-state first-order proposals and retrospective checks on public data."""
import csv
import json
from pathlib import Path

from fsdmrg.run import linear_extrapolation
from fsdmrg.summarize import current_dimension

ROOT = Path("..")
ROLES = ("vacuum", "current", "stress")


def read(file):
    return json.loads(Path(file).read_text())


def require(test, what):
    if not test:
        raise ValueError(what)


def save(file, rows):
    with Path(file).open("x", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def combination(q, j, t):
    return (q-j)+2*(t-j)


def compute(row, slopes):
    q, j, t, s = row
    dq, dj, dt, ds = slopes
    gap = j-q
    f, df = combination(q,j,t), combination(dq,dj,dt)
    r, dr = f/gap, (df-f/gap*(dj-dq))/gap
    delta = current_dimension(dict(vacuum=q, S=s, current=j))
    ddelta = (2*(ds-dq)-delta*(dj-dq))/gap
    require(abs(df) > 1e-8 and abs(dr) > 1e-8, "ill-conditioned tangent")
    return dict(E0=q, EJ=j, ET=t, ES=s, dE0=dq, dEJ=dj, dET=dt, dES=ds,
                F=f, dF=df, R=r, dR=dr, g_from_F=.9437-f/df, g_from_R=.9437-r/dr,
                Delta_S=delta, dDelta_S=ddelta, linear_Delta_S=delta-ddelta*f/df)


def estimate():
    measurements = [read(ROOT/"response-6-10-02"/f"response-10-{i}.json") for i in range(6)]
    expected = (("pair",6),("current",5),("stress",5),("pair",4),("current",3),("stress",3))
    for item, tag in zip(measurements, expected):
        require((item["name"],item["generation"]) == tag and item["g"] == .9437
                and item["energy_error"] < 1e-8, "wrong sample")
    rows = []
    for i, name in ((3,"early"),(0,"final")):
        data = [measurements[k] for k in (i,i+1,i+2,i)]
        x, dx = ([d[field][j] for d,j in zip(data,(0,0,0,1))]
                 for field in ("energy","slope"))
        rows.append(dict(point=name, **compute(x,dx)))
    save("tangents.csv", rows)
    return rows


def records(n, role, g):
    if n == 10:
        doc = read(ROOT/"n10-jt-01"/f"N10-{role}"/"result.json")
    else:
        doc = read(ROOT/"small-convergence-03"/f"N{n}-{role}-0"/"result.json")
    ident = doc["identity"]
    require(ident["target"] == role and ident["config"]["N"] == n and ident["config"]["g"] == g,
            "role or coupling mismatch")
    groups = {}
    for r in doc["records"]:
        if n != 10 and r["final"]:
            continue  # original hold-out stopping protocol reserves these two sweeps
        groups.setdefault(r["M"], []).append(r)
    values = []
    for m, group in groups.items():
        last = group[-1]
        whole = [abs(x) for r in group for x in r["discarded"]]
        values.append(dict(M=m, E=last["energies"][0], stage=max(whole),
                           tail=max(map(abs,last["discarded"][-2:]))))
    return values


def fitted(rows, key):
    stages = [dict(discarded_weight=r[key], energy_physical=r["E"]) for r in rows]
    require(len(stages) == 3, "incomplete window")
    w = [r[key] for r in rows]
    if not w[0] > w[1] > w[2] > 1e-13:
        return None
    return linear_extrapolation(stages)


def replay(tangents):
    # Only the final scoring uses reference energies. No fitting to those energies.
    with Path("reference.csv").open() as f:
        inputs = list(csv.DictReader(f))
        ref = {int(r["N"]):[float(r[k]) for k in ("E0","E_J","E_stress")] for r in inputs}
        couplings = {int(r["N"]):float(r["g"]) for r in inputs}
        couplings[10] = .9437
    with Path("levels.csv").open() as f:
        ten = {r["state"]:float(r["E_ed"]) for r in csv.DictReader(f)
               if int(r["N"]) == 10 and float(r["g"]) == couplings[10]}
    ref[10] = [ten[k] for k in ("vacuum","J_mu","T_munu")]
    out = []
    for n in (6,7,8,10):
        e = {k:records(n,k,couplings[n]) for k in ROLES if n!=10 or k!="vacuum"}
        j,t = e["current"],e["stress"]
        for i in range(2,len(j)):
            require(j[i]["M"]==t[i]["M"], "unmatched M")
            if n == 10:
                snap = tangents[i-2]
                require(abs(snap["EJ"]-j[i]["E"]) < 1e-8 and abs(snap["ET"]-t[i]["E"]) < 1e-8,
                        "stage does not match measured response")
            q = tangents[i-2]["E0"] if n==10 else e["vacuum"][i]["E"]
            for key in ("stage","tail"):
                jfit,tfit = [fitted(rows[i-2:i+1],key) for rows in (j,t)]
                actual = combination(*ref[n])
                raw = combination(q,j[i]["E"],t[i]["E"])
                row = dict(N=n,M=j[i]["M"],weight=key,eligible=bool(jfit and tfit),
                           F_ED=actual,F_raw=raw,err_raw=raw-actual)
                for method, field in (("two","E_extrap_last2"),("three","E_extrap")):
                    val = combination(q,jfit[field],tfit[field]) if row["eligible"] else None
                    row["F_"+method] = val
                    row["err_"+method] = val-actual if val is not None else None
                    row["g_"+method] = (.9437-val/tangents[i-2]["dF"]
                                        if n==10 and val is not None else None)
                out.append(row)
    save("weight_windows.csv",out)
    for key in ("stage","tail"):
        valid = [x for x in out if x["weight"]==key and x["eligible"] and x["N"]!=10]
        print(key, len(valid), {m:sum(abs(x["err_"+m])<abs(x["err_raw"]) for x in valid)
                                for m in ("two","three")})
    print("TEN", [x for x in out if x["N"]==10])


if __name__ == "__main__":
    replay(estimate())
