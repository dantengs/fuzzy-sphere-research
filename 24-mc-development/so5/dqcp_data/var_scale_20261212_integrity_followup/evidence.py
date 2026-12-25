"""Read-only follow-up on the design, reporting and negative controls. Run with Python -B."""
import ast
import csv
import hashlib
import json
import math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = OUT.parent / "var_scale_20261212"
METHODS = DATA.with_name(DATA.name + "_methods")
AUDIT = DATA.with_name(DATA.name + "_integrity_audit")
HISTORY = ROOT / "results" / "so5_ed_audit_20261212"
ORIGINAL = ROOT / "dqcp_v2" / "cluster_stage1_campaign.py"
inputs = {}

def mark(p):
    inputs[p.relative_to(ROOT).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    return p

def read(p):
    return json.loads(mark(p).read_text(encoding="utf-8-sig"))

def csv_rows(p):
    with mark(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def pilots():
    tree = ast.parse(mark(ORIGINAL).read_text(encoding="utf-8-sig"))
    tables = {x.target.id: ast.literal_eval(x.value) for x in tree.body
              if isinstance(x, ast.AnnAssign) and isinstance(x.target, ast.Name)
              and x.target.id in ("STAGE1_EXACT_ED", "STAGE1_SPECS")}
    points = {}
    for name, spec in tables["STAGE1_SPECS"].items():
        n, g, dt = spec["N"], spec["g"], spec["dt"]
        exact = tables["STAGE1_EXACT_ED"][n,g]
        ej, ep = spec["pilot_ej"], spec["pilot_ephi"]
        item = dict(pilot=[ej, ep], ed=[exact["E_J"], exact["E_phi"]])
        item["both_rounded"] = [round(a, 2) for a in item["ed"]] == item["pilot"]
        points[name] = item
        if g != 1.:
            continue
        old = read(HISTORY/"source"/f"stage1_N{n}_g1.0_main.json")
        new = read(DATA/f"n{n}.json")
        plan = old["plan"]
        assert [plan["pilot_ej"], plan["pilot_ephi"]] == item["pilot"]
        # Rebuild only the g=1 production geometry. Neither multistate fits nor new ED values enter.
        last = math.ceil(2*(spec["x_max"]+spec["extra_x"])/(ej*dt))
        t = np.arange(1,last+1)*dt
        window = [float(t[np.argmin(abs(t-2*x/ej))]) for x in spec["j_fit_x"]]
        ext = max(2.4,1.5*math.sqrt(n),1.2*math.sqrt(n),5.5/ep)
        steps = 2*math.ceil(ext/dt)+last+spec["n_anchors"]-1
        steps += steps%2
        assert steps==old["slices"]==new["config"]["slices"]
        assert new["window"]==plan["multiplet_fit_window"]
        assert new["config"]["pairs"]==plan["pairs"] and new["config"]["relatives"]==plan["relatives"]
        np.testing.assert_allclose(new["window"],window,rtol=0,atol=1e-12)
        item.update(slices=steps,theta=steps*dt,tau_max=t[-1],window=window,old_new_geometry_equal=True)
    return points

def forecast(n, k, start, matrix, stress):
    # Reconstruct predictions from training parameters only. No re-fitting to validation.
    with np.load(mark(DATA/f"new{n}.npz"),allow_pickle=False) as z:
        train = z["id"] % 3 == 0
        v = ~train
        w = z["weight"].sum(1)
        c = z[k].sum(1)[:,start:].real
    y = np.stack((c[:,:,0,0],(c[:,:,0,1]+c[:,:,1,0])/2,c[:,:,1,1]),axis=-1)
    validation = y[v].sum(0)/w[v].sum()
    tr = y[train].reshape(train.sum(),-1)
    u = (tr - np.outer(w[train],tr.sum(0)/w[train].sum()))/w[train].mean()
    cov = u.T@u/(len(tr)-1)*(1/len(tr)+1/v.sum())
    metric = .9*cov+.1*np.diag(cov.diagonal())
    t = .04*np.arange(y.shape[1])
    scores = {}
    for states in (2,3):
        pair, = [x for x in matrix if x["size"]==n and x["channel"]==k and x["K"]==states]
        f = pair["main" if start==1 else "late"]
        z0 = np.array(f["training"]["amplitudes"])*f["scale"]
        e = f["training"]["E"]
        C = np.einsum("ta,ai,aj->tij",np.exp(-np.outer(t,e)),z0,z0)
        diff = C[:,[0,0,1],[0,1,1]]-validation
        r = diff.ravel()
        score = r @ np.linalg.solve(metric,r) / len(r)
        np.testing.assert_allclose(score,stress[str(n)][k][str(start)][str(states)]["losses"][0],rtol=1e-9)
        scores[states] = dict(training_E0=e[0],validation_refit_E0=f["E0"],
                              loss=score,mse=np.mean(diff*diff,axis=0).tolist(),
                              diagonal_metric_loss=float(np.mean(r*r/cov.diagonal())))
    scores["ratio_MSE_3_over_2_by_00_01_11"] = (np.array(scores[3]["mse"])/scores[2]["mse"]).tolist()
    scores["ratio_diagonal_loss_3_over_2"] = scores[3]["diagonal_metric_loss"]/scores[2]["diagonal_metric_loss"]
    scores["ratio_weighted_loss_3_over_2"] = scores[3]["loss"]/scores[2]["loss"]
    return scores

def count_tests():
    ref = read(HISTORY/"ed.json")["values"]
    records = read(METHODS/"robust.json")
    counts = {}
    for n in (8,12):
        for channel in ("phi_perp","dJ","tensor_T","dT"):
            rows = [x for x in records if x["n"]==n and x["key"]==channel]
            assert len(rows)==len({(r["fold"],r["shrink"]) for r in rows})==9
            ed = ref[str(n)][channel]
            counts[f"{n}_{channel}"] = dict(
                total=len(rows), lower_prediction_loss=sum(x["change"]<0 for x in rows),
                closer_E0=sum(abs(x["three"]["energy"]-ed)<abs(x["two"]["energy"]-ed) for x in rows),
                warning_combinations=sum(any(x[m][field] for m in ("two","three")
                                             for field in ("training_flags","flags")) for x in rows))
    return counts

def budgets():
    splits = csv_rows(AUDIT/"dJ_splits.csv")
    result = []
    for n in ("8","12"):
        for fold in ("0","1","2"):
            subset = {x["method"]:x for x in splits if x["N"]==n and x["training_remainder"]==fold}
            errors = {k:float(v["abs_error"]) for k,v in subset.items() if k.startswith("cap")}
            result.append(dict(n=int(n),fold=int(fold),candidate_abs_error=errors,closest_among_caps=min(errors,key=errors.get),
                               raw_abs_error=float(subset["raw"]["abs_error"])))
    return result

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    matrix = read(METHODS/"matrix_results.json")["results"]
    stress = read(METHODS/"stress.json")
    result = dict(pilot_comparison=pilots(),projection_ranks=budgets(),
                  matrix_comparison=count_tests(),
                  tensor_T12={f"from_{.04*i:.2f}":forecast(12,"tensor_T",i,matrix,stress) for i in (1,3)},
                  sha256=inputs)
    (OUT/"evidence.json").write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(result["pilot_comparison"])
    print(result["matrix_comparison"])
    print(result["tensor_T12"])
