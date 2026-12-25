"""Reproduce PLAN.md, using only the small-size open runs.

Fit the single factor on N=6,7 before scoring N=8. The ED table is
never read by sample.py and never used by the per-stage stop decision.
"""
import csv
import json
import math
import sys
from pathlib import Path

ROLES = ("vacuum", "current", "stress")
LABELS = ((0, 0), (1, 3), (2, 0))
BUDGETS = (1e-3, 1e-4, 1e-5, 1e-6)
FLOOR = 1e-10


def check(test, msg):
    if not test:
        raise ValueError(msg)


def save(root, name, rows):
    with (root/name).open("x", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def level(history, ell, c2):
    prev, out = None, []
    for k in range(8):
        first = [h[2*k] for h in history]
        last = [h[2*k+1] for h in history]
        m = last[0]["M"]
        check(all(r["M"] == m and not r["final"] and len(r["discarded"]) == 4
                  and len(r["aux_sweeps"]) == 4 and r["gram_error"] < 1e-8
                  and not any(r["noises"][-2:]) for r in first + last), "bad stage")
        check(k == 0 or m > prev["M"], "wrong order")
        energies = [r["energies"][0] for r in last]
        sweep = [abs(e-r["energies"][0]) for e, r in zip(energies, first)]
        weight = max(abs(z) for r in last for z in r["discarded"][-2:])
        spin = max(abs(r["L2"][0]-ell*(ell+1))/(2*(ell+1)) for r in last)
        internal = max(abs(r["C2"][0]-c2)/2 for r in last)
        change = max(abs(x-y) for x, y in zip(energies, previous_e)) if k else None
        same = abs(energies[0]-energies[1])
        valid = (k >= 2 and change <= max(FLOOR, prev["step"])
                 and (weight <= 1e-13 or weight < prev["weight"]))
        term = change*weight/(prev["weight"]-weight) if valid and weight > 1e-13 else 0.
        raw = max(FLOOR, max(sweep), same, change, term) if valid else None
        seconds = sum(r["dmrg_s"] for r in first+last)
        row = dict(stage=k+1, M=m, energy=energies[0], independent=energies[1],
                   sweep0=sweep[0], sweep=max(sweep), seed_gap=same, step=change,
                   weight=weight, linear=term if valid else None, structural=valid,
                   raw=raw, spin=spin, casimir=internal, scan_both_s=seconds,
                   used0=last[0]["used"], used1=last[1]["used"])
        check(all(x is None or math.isfinite(x) for x in row.values()), "non-finite")
        out.append(row)
        previous_e, prev = energies, row
    return out


def read_history(root, n, g):
    levels, extra = [], 0.
    for role, (ell, c2) in zip(ROLES, LABELS):
        histories = []
        for rep in range(2):
            folder = root / f"N{n}-{role}-{rep}"
            data = json.loads((folder/"result.json").read_text())
            ident = data["identity"]
            check(ident["start"] == rep and ident["target"] == role
                  and ident["config"]["N"] == n and ident["config"]["g"] == g,
                  "incompatible source")
            check(ident["sector"] == [2*int(role == "current"), 0, 2*ell]
                  and ident["C2_penalty"] == (8. if ell == 2 else 0.), "wrong sector")
            if ident["run"].endswith("03"):
                verified = json.loads((folder/"checked.json").read_text())
                check(verified["identity"] == ident and ident["per_block"] == 2,
                      "missing final repetition")
            h = data["records"]
            check(len(h) == 17 and h[-1]["final"] and h[-1]["noises"] == [0.,0.],
                  "incomplete trajectory")
            extra += h[-1]["dmrg_s"]
            histories.append(h)
        levels.append(level(histories, ell, c2))
    return levels, extra


def fit(sets, reference):
    # max over all eligible train-state windows, including failures.
    ratios = [abs(r["energy"]-ref)/r["raw"] for n in (6, 7)
              for seq, ref in zip(sets[n][0], reference[n])
              for r in seq if r["structural"]]
    check(ratios, "no training windows")
    return 2*max(1., max(ratios)), len(ratios), max(ratios)


def predict(steps, factor):
    q, j, t = steps
    x, y = j["energy"]-q["energy"], t["energy"]-q["energy"]
    check(x > 0 and y > 0, "nonpositive gap")
    naive = max((q["sweep0"]+j["sweep0"])/x, (q["sweep0"]+t["sweep0"])/y)
    lab = max(max(a["spin"], a["casimir"]) for a in steps)
    fields = dict(stage=q["stage"], M=q["M"], gap_J=x, gap_T=y,
                  Delta_T=2*y/x, F=2*y-3*x, naive=naive, labels=lab,
                  predicted_rel=None, B_J=None, B_T=None, B_Delta=None, B_F=None)
    if all(s["structural"] for s in steps):
        v0, vj, vt = [factor*u["raw"] for u in steps]
        bj, bt = v0+vj, v0+vt
        if x > bj and y > bt:
            r = y/x
            fields.update(predicted_rel=max(bj/(x-bj),bt/(y-bt)), B_J=bj, B_T=bt,
                          B_Delta=2*(vt+abs(r)*vj+abs(r-1)*v0)/(x-bj), B_F=2*vt+3*vj+v0)
    return fields


def score(n, name, runs, reference, factor, levels, gaps, decisions):
    states, extra = runs
    total = sum(r["scan_both_s"] for seq in states for r in seq)
    for role, seq, ref in zip(ROLES, states, reference):
        for r in seq:
            err = abs(r["energy"]-ref)
            u = r["raw"]*factor if r["structural"] else None
            levels.append(dict(run=name, N=n, role=role, **r, error=err, estimated=u,
                               covered=None if u is None else err <= u))
    gx, gy = reference[1]-reference[0], reference[2]-reference[0]
    cum = 0.
    table = []
    for triple in zip(*states):
        check(len({s["M"] for s in triple}) == 1, "unmatched ladders")
        cum += sum(s["scan_both_s"] for s in triple)
        p = predict(triple, factor)
        ej, et = abs(p["gap_J"]-gx)/gx, abs(p["gap_T"]-gy)/gy
        err = max(ej, et)
        row = dict(run=name, N=n, **p, true_J_rel=ej, true_T_rel=et, true_max_rel=err,
                   true_Delta_abs=abs(p["Delta_T"]-2*gy/gx),
                   true_F_abs=abs(p["F"]-(2*gy-3*gx)),
                   covered=(err <= p["predicted_rel"] if p["predicted_rel"] is not None else None),
                   scan_both_s=cum, remaining_fraction=max(0.,1-cum/total))
        gaps.append(row)
        table.append(row)
    # Use only non-ED fields of each record to choose a stopping point.
    for target in BUDGETS:
        for rule in ("naive", "joint"):
            held = None
            last = False
            for p in table:
                ok = (p["predicted_rel"] is not None and
                      max(p["predicted_rel"], p["labels"]) <= target)
                if ((rule == "naive" and p["naive"] <= target) or
                        (rule == "joint" and ok and last)):
                    held = p
                    break
                last = ok
            def field(k):
                return None if held is None else held[k]
            decisions.append(dict(run=name, N=n, eps=target, rule=rule, M=field("M"),
                     true_J_rel=field("true_J_rel"), true_T_rel=field("true_T_rel"),
                     true_max_rel=field("true_max_rel"), predicted_rel=field("predicted_rel"),
                     true_Delta_abs=field("true_Delta_abs"), B_Delta=field("B_Delta"),
                     false_accept=(held["true_max_rel"] > target if held else None),
                     full_scan_s=total, validation_extra_s=extra,
                     stop_scan_s=field("scan_both_s"), saved=field("remaining_fraction")))


def main(base, reference_path, out, include_eight):
    with reference_path.open() as f:
        reference = {int(x["N"]):x for x in csv.DictReader(f)}
    check(set(reference) == {6,7,8}, "unexpected reference rows")
    ed = {n:[float(x[k]) for k in ("E0","E_J","E_stress")] for n,x in reference.items()}
    sets = {n:read_history(base/"run03", n, float(reference[n]["g"])) for n in (6,7)}
    k, count, worst = fit(sets, ed)
    print("CALIBRATION", k, count, worst, flush=True)
    if include_eight:
        sets[8] = read_history(base/"run03", 8, float(reference[8]["g"]))
    levels, gaps, decisions = [], [], []
    for n, data in sets.items():
        score(n,"03",data,ed[n],k,levels,gaps,decisions)
    for tag in ("01","02"):
        data = read_history(base/("run"+tag),6,float(reference[6]["g"]))
        score(6,tag,data,ed[6],k,levels,gaps,decisions)
    out.mkdir(exist_ok=False)
    save(out,"levels.csv",levels)
    save(out,"gaps.csv",gaps)
    save(out,"stops.csv",decisions)
    (out/"calibration.json").write_text(json.dumps(dict(K=k, windows=count,
                        worst_ratio=worst,train=[6,7],transfer=[8] if include_eight else []),
                        indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    base, ref, out, mode = sys.argv[1:]
    check(mode in ("fit", "check"), "use fit or check")
    main(Path(base), Path(ref), Path(out), mode == "check")
