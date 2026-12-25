"""Read archived physical expectations only. Never request a new sweep or ED."""
import csv
from math import fsum
from pathlib import Path
from statistics import median
import sys

from small_convergence import assess
from report import check, load, write
from support import exchange

COEF = (1., -3., 2.)
NAMES = ("vacuum", "J", "T")


def read(path):
    with path.open() as data:
        return list(csv.DictReader(data))


def weighted(values):
    return fsum(k*v for k,v in zip(COEF, values))


def variation(values):
    return fsum(abs(k*v) for k,v in zip(COEF, values))


def history(root):
    """Original run03 uses consecutive 4+4 sweeps with small re-entry noise."""
    old = {(int(r["N"]), int(r["M"])):r for r in read(root/"check"/"gaps.csv")
           if r["run"] == "03"}
    data = []
    for ref in read(root/"reference.csv"):
        n, g = int(ref["N"]), float(ref["g"])
        exact = [float(ref[k]) for k in ("E0", "E_J", "E_stress")]
        checked, _ = assess.read_history(root/"run03", n, g)
        for rep in (0, 1):
            source = [load(root/"run03"/f"N{n}-{role}-{rep}"/"result.json")["records"]
                      for role in assess.ROLES]
            previous = None
            for i, states in enumerate(zip(*source)):
                first = states[0]
                m, count = first["M"], len(first["noises"])
                check(all(r["M"] == m and len(r["noises"]) == count and r["gram_error"] < 1e-8
                          for r in states), "unaligned scan")
                kind = ("extra2" if first["final"] else
                        "extra4" if i%2 else "increase4" if i else "cold4")
                energy = [r["energies"][0] for r in states]
                errors = [a-b for a,b in zip(energy, exact)]
                df = weighted(errors)
                check(abs(df-weighted(energy)+weighted(exact)) < 1.e-10, "F convention")
                if kind == "extra4":
                    key = "energy" if rep == 0 else "independent"
                    check(energy == [items[i//2][key] for items in checked], "history mismatch")
                    if rep == 0:
                        check(abs(abs(df)-float(old[n,m]["true_F_abs"])) < 1.e-10,
                              "incorrect old matching error")
                delta = [a-b for a,b in zip(energy, previous)] if previous else None
                row = dict(N=n, g=g, rep=rep, index=i, M=m, step=kind, sweeps=count,
                           sweep_s=sum(r["dmrg_s"] for r in states),
                           measure_s=sum(r["measure_s"] for r in states),
                           peak_kib=max(r["rss_kib"] for r in states), F=weighted(energy),
                           F_error=df, sum_error=variation(errors),
                           F_change=weighted(delta) if delta else None,
                           sum_change=variation(delta) if delta else None)
                for j, (tag,r) in enumerate(zip(NAMES, states)):
                    row.update({tag+"_err":errors[j], tag+"_change":delta[j] if delta else None,
                                tag+"_L2":r["L2"][0], tag+"_C2":r["C2"][0],
                                tag+"_discarded":max(abs(d) for d in r["discarded"][-2:])})
                data.append(row)
                previous = energy
    check(len(data) == 3*2*17, "missing archived runs")
    return data


def windows(data, out):
    """Compare adjacent steps on the same trajectory, including non-improvements."""
    rows = []
    for first, same, larger in zip(data, data[1:], data[2:]):
        if same["step"] != "extra4" or larger["step"] != "increase4":
            continue
        check(first["M"] == same["M"] < larger["M"] and
              all(r["rep"] == first["rep"] and r["N"] == first["N"]
                  and r["sweeps"] == 4 for r in (same, larger)), "bad window")
        w = max(same[tag+"_discarded"] for tag in NAMES)
        cost_ratio = same["sweep_s"] / larger["sweep_s"]
        ratio = larger["sum_change"]/same["sum_change"] if same["sum_change"] else None
        rows.append(dict(N=first["N"], rep=first["rep"], M=first["M"], next_M=larger["M"],
                         weight=w, resolved=w > 1.e-13, F4=first["F_error"],
                         F8=same["F_error"], next_F4=larger["F_error"],
                         same_s=same["sweep_s"], larger_s=larger["sweep_s"],
                         same_B=same["sum_change"], larger_B=larger["sum_change"],
                         ratio=ratio, per_second_ratio=ratio*cost_ratio if ratio is not None else None,
                         same_F_better=abs(same["F_error"]) < abs(first["F_error"]),
                         larger_F_better=abs(larger["F_error"]) < abs(same["F_error"]),
                         same_sum_better=same["sum_error"] < first["sum_error"],
                         larger_sum_better=larger["sum_error"] < same["sum_error"]))
    check(len(rows) == 42, "partial window table")
    write(out/"windows.csv", rows)
    summary = []
    for n in (6,7,8,"all"):
        group = [r for r in rows if r["resolved"] and (r["N"] == n or n == "all")]
        counts = {k:sum(r[k] for r in group) for k in ("same_F_better","larger_F_better",
                                                       "same_sum_better","larger_sum_better")}
        stats = {tag+"_"+key:fn(r[key] for r in group)
                 for tag,fn in (("min",min),("median",median))
                 for key in ("ratio","per_second_ratio")}
        summary.append(dict(N=n, count=len(group), **counts, **stats))
    write(out/"windows_summary.csv", summary)


def margins(batch, target, rep, index, m, axis, x0, x1, a0, a1, b0, b1):
    report = exchange(x0, x1, a0, a1, b0, b1)
    reverse = exchange(x1, x0, a1, a0, b1, b0)
    check(report["left_margin"] == reverse["right_margin"]
          and report["right_margin"] == reverse["left_margin"]
          and report["violation"] == reverse["violation"], "endpoint symmetry")
    return dict(batch=batch, target=target, rep=rep, index=index, M=m, axis=axis,
                x0=x0, x1=x1, a0=a0, a1=a1, slope0=b0, slope1=b1, **report)


def support_data(root, out):
    # The historical Hermite predictor already validated signs and normalization of P.
    j = load(root/"coupling_n6"/"proposals.json")
    check(j["roles"] == list(assess.ROLES) and j["points"] == [.84, .88], "wrong endpoints")
    result = []
    for role, values, slopes in zip(assess.ROLES, j["E"], j["dE"]):
        if role == "stress":
            for i, side in enumerate(("left", "right")):
                checkset = load(root/"coupling_n6"/side/role/"checked.json")
                check(checkset["identity"]["source"] == j["source"]
                      and checkset["identity"]["C2_penalty"] == 8.
                      and checkset["measured"]["H"] == values[i], "endpoint mismatch")
                values[i] += 8.*checkset["measured"]["C2"]
        r = margins("coupling_n6", role, None, None, None, "g", *j["points"], *values, *slopes)
        check(r["violation"] < 1.e-10, "historical endpoints changed")
        result.append(r)
    groups = {}
    for row in read(out/"stages.csv"):
        key = tuple(row[k] for k in ("batch", "point", "N", "g", "rep", "role", "seed",
                                     "index", "M", "final"))
        group = groups.setdefault(key, {})
        check(row["variant"] not in group, "duplicate candidate")
        group[row["variant"]] = row
    for (batch,point,n,g,rep,role,seed,index,m,final), rows in groups.items():
        # Separate paths can have different realized dimensions. Report the witness,
        # not an assertion of identical feasible sets or a reason to discard data.
        for a,b,axis in (("soft","base","lambda"), ("both","short","lambda"),
                         ("both" if role == "T" else "short","angular","eta")):
            if a not in rows or b not in rows:
                continue
            def flags(r):
                lam, eta, h, c, l = [float(r[k]) for k in ("lam","eta","H","C2","L2")]
                d = l - (2. if role == "J" else 6.)
                return (lam if axis == "lambda" else eta), h+lam*c+eta*d, (c if axis == "lambda" else d)
            x0,a0,b0 = flags(rows[a])
            x1,a1,b1 = flags(rows[b])
            check(x0 < x1 and rows[a]["sweeps"] == rows[b]["sweeps"], "bad pairing")
            result.append(margins(batch+"/"+point+"/"+a+"-"+b, role, rep, index, m, axis,
                                  x0, x1, a0, a1, b0, b1))
    return result


def main(out):
    check(exchange(0,1,0,2,0,-2) == dict(left_margin=4.,right_margin=-2.,violation=2.),
          "wrong endpoint")
    check(exchange(1,1,2,5,-2,5)["violation"] == 3., "same point check")
    root = Path("v0.4.0/results_cluster")
    data = history(root/"small_convergence")
    tests = support_data(root, out)
    write(out/"trajectory.csv", data)
    windows(data, out)
    write(out/"support.csv", tests)
    print("CROSS_CHECKED", len(data), len(tests))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
