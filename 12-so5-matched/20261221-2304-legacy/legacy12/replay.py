"""Reproduce only the specified old singlet central fits, never load spectra."""
import ast
import hashlib
import json
from pathlib import Path
import sys
import numpy as np


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def old_code(path, digest):
    raw = path.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == digest, "source changed")
    module = ast.parse(raw)
    fit, = [a for a in module.body if isinstance(a, ast.FunctionDef)
            and a.name == "_fit_exp_amp_gap"]
    run, = [a for a in ast.walk(module) if isinstance(a, ast.FunctionDef)
            and a.name == "_run_gevp"]
    # These statements are taken verbatim from the pinned function AST.
    def statement(name):
        found, = [a for a in ast.walk(run) if isinstance(a, ast.Assign) and
                  len(a.targets) == 1 and isinstance(a.targets[0], ast.Name)
                  and a.targets[0].id == name]
        return found
    def compile_part(stmts):
        return compile(ast.Module(body=stmts, type_ignores=[]), str(path), "exec")
    g = {"np":np}
    exec(compile_part([fit]), g)
    return (g[fit.name], compile_part([statement("valid_idx")]),
            compile_part([statement(k) for k in ("tf","cf","ef","wl")]))


def main():
    plan = json.loads(Path("plan.json").read_text())
    fit, select, transform = old_code(Path(plan["project"])/plan["source"], plan["source_sha256"])
    src = json.load(sys.stdin)
    check(src["n"]==12 and src["g"]==1 and src["task_id"]==plan["task_id"] and
          src["labels"]==["H_pair","V2_pair","V4_pair"] and src["shift"]==3, "wrong data")
    methods = plan["methods"]
    env = {}
    for method in methods:
        row = src[method]
        check(row["t0"] == plan["t0"] and len(row["taus"]) == len(row["lambda0"])
              == len(row["lambda0_se"]), "bad time grid")
        e = dict(np=np, gt_list=row["taus"], lam_full=row["lambda0"], lam_se=row["lambda0_se"])
        exec(select, e)
        env[method] = e
    chosen = {m:[env[m]["gt_list"][i] for i in env[m]["valid_idx"]] for m in methods}
    common = sorted(set(chosen[methods[0]]) & set(chosen[methods[1]]))
    check(len(common)==4 and np.allclose(common, plan["common"], rtol=0, atol=1e-12),
          "intersection differs from preregistration")

    def run(m, idx, equal=False):
        e = dict(env[m], valid_idx=idx)
        exec(transform, e)
        t, c = e["tf"], e["cf"]
        w = np.ones_like(t) if equal else e["wl"]
        check(np.all(c > 0) and np.all(w > 0) and np.all(np.isfinite(w)), "invalid fit input")
        amp, gap = fit(t, c, w)
        # Closed form of the same intercept-plus-slope fit on the same grid.
        dt = t - np.average(t, weights=w)
        coeff = -w*dt/np.sum(w*dt**2)
        other = float(coeff @ (np.log(c)-np.average(np.log(c), weights=w)))
        check(abs(gap-other) <= 1e-12, "weighted slope cross-check")
        return dict(index=idx, tau=t.tolist(), gap=gap, amp=amp,
                    weights=w.tolist(), log_coefficients=coeff.tolist(),
                    slope_check_abs=abs(gap-other))

    rows = {}
    for m in methods:
        idx = env[m]["valid_idx"]
        hist = run(m, idx)
        err = abs(hist["gap"] - src[m]["gap"])
        check(err <= 1e-12, "historical gap mismatch")
        rows[m] = dict(historical=hist, archived_gap=src[m]["gap"], replay_abs=err)
    for m in methods:
        short = [env[m]["gt_list"].index(t) for t in common]
        rows[m]["common_weighted"] = (rows[m]["historical"] if short == env[m]["valid_idx"]
                                      else run(m, short))
        rows[m]["common_equal"] = run(m, short, True)
    diff = {k:rows[methods[1]][k]["gap"]-rows[methods[0]][k]["gap"]
            for k in ("historical","common_weighted","common_equal")}
    result = dict(task_id=src["task_id"], t0=plan["t0"], shift_steps=src["shift"],
                  dt=src["dt"], selected=src["selected"], fits=rows, diff_minus_raw=diff,
                  contrast_components=dict(common_equal=diff["common_equal"],
                       reweight=diff["common_weighted"]-diff["common_equal"],
                       window=diff["historical"]-diff["common_weighted"]),
                  python=sys.version, numpy=np.__version__, replay_passed=True,
                  scope=plan["scope"])
    with Path("result.json").open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
