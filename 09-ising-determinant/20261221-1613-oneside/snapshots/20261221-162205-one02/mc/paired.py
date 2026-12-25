"""Locked comparison only after separate prediction seal and source audit.

python -I -B paired.py OLD_DIR NEW_DIR REFERENCE_JSON PREVIOUS_COMPARISON 5
Each MC directory is read-only. Only paired.json in a new directory is created.
"""
import copy
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np


def local_module(name):
    spec = importlib.util.spec_from_file_location("oneside_"+name, Path(__file__).with_name(name+".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


mc = local_module("analysis")
cmp = local_module("compare")
TOL = 1e-9
SHAPE = (mc.EDGES, 2, 4, 2, 2, 2, 2)


def check(condition):
    if not condition:
        raise ValueError("inconsistent comparison inputs")


def common_paths(previous, candidate):
    a = previous/"raw.bin.paths"
    b = candidate/"raw.bin.paths"
    check(a.stat().st_size == b.stat().st_size == mc.PATHS*16*5*5*16)
    with a.open("rb") as f, b.open("rb") as g:
        while True:
            data = f.read(4*1024*1024)
            check(data == g.read(len(data)))
            if not data:
                break


def replicate_groups(raw):
    raw = .5*(raw+raw.swapaxes(-1, -2))
    groups = []
    for t in range(2):
        edges = mc.extrapolate(raw[:, t]).sum(axis=1)
        estimates, _ = mc.estimate(edges, mc.BLOCKS)
        items = {key+"."+name: estimates[key][:, i, j]
                 for key in cmp.MATRICES for name, i, j in cmp.UNIQUE}
        items.update({key: estimates[key] for key in cmp.ENERGIES})
        groups.append(items)
    return groups


def tests(row):
    values = {key+"."+name: row[key]["entries"][name]
              for key in cmp.MATRICES for name, _, _ in cmp.UNIQUE}
    values.update({key: row[key] for key in cmp.ENERGIES})
    return values


def same_value(x, y):
    if y is None:
        return not math.isfinite(x)
    return math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-11)


def frozen_report(path, estimate_bytes, reference):
    # Reuse the sealed old verdict. No evaluation of old MC against ED here.
    saved = path.read_bytes()
    result = json.loads(saved, object_pairs_hook=cmp.unique_keys)
    check(result["estimate_sha256"] == hashlib.sha256(estimate_bytes).hexdigest())
    check(result["reference_sha256"] == hashlib.sha256(reference.read_bytes()).hexdigest())
    check(result["point"] == dict(cmp.COUPLINGS, N=5, Ne=5))
    check(result["blocks"] == mc.BLOCKS and result["paths"] == mc.PATHS)
    check(result["primary_beta"] == cmp.BETAS[-1])
    check(tuple(row["beta"] for row in result["rows"]) == tuple(cmp.BETAS))
    rules = result["rules"]
    check(rules["tests"] == cmp.TESTS and rules["df"] == cmp.BLOCKS-1)
    check(rules["alpha"] == cmp.ALPHA and rules["absolute_tolerance"] == cmp.ABS_TOL)
    check(rules["relative_goal"] == cmp.GOAL and
          math.isclose(rules["tcrit"], cmp.TCRIT, rel_tol=1e-13, abs_tol=1e-14))
    return result, hashlib.sha256(saved).hexdigest()


def load(directory, reference, candidate, previous_comparison=None):
    check(candidate == (previous_comparison is None))
    estimate_bytes = (directory/"estimate.json").read_bytes()
    est = json.loads(estimate_bytes, object_pairs_hook=cmp.unique_keys)
    meta = json.loads((directory/"raw.bin.json").read_text(encoding="utf-8"))
    identity = dict(N=5, Ne=5, paths=mc.PATHS, blocks=mc.BLOCKS, edges=mc.EDGES,
                    width=512, seed=0xC149E32B603F7A85+5*0x1000000,
                    matchings=4, rotations=0 if candidate else 196, dt=1/240, **cmp.COUPLINGS)
    for obj in (meta, est, est["raw_metadata"]):
        check(all(obj[k] == v for k, v in identity.items()))
        check(obj.get("estimator") == ("oneside-v1" if candidate else None))
    raw_path = directory/"raw.bin"
    check(raw_path.stat().st_size == 8*int(np.prod(SHAPE)))
    raw = np.fromfile(raw_path, dtype="<f8").reshape(SHAPE)
    check(np.isfinite(raw).all())
    groups = replicate_groups(raw)
    if candidate:
        report = cmp.compare(directory/"estimate.json", reference, 5)
        check(report["estimate_sha256"] == hashlib.sha256(estimate_bytes).hexdigest())
        previous_hash = None
    else:
        report, previous_hash = frozen_report(previous_comparison, estimate_bytes, reference)
    for row, group in zip(report["rows"], groups):
        for key, item in tests(row).items():
            check(same_value(group[key][0], item["mc"]))
            check(same_value(mc.se(group[key]), item["se"]))
    return report, groups, previous_hash


def no_increase(new, old):
    return new is not None and old is not None and new <= old+TOL


def compare_sets(previous, candidate, old_groups, new_groups):
    failed = []
    for label, report in (("previous", previous), ("candidate", candidate)):
        for key in ("finite_gate_pass", "primary_pass", "energies_pass"):
            if not report[key]:
                failed.append(label+"."+key)
    rows = []
    for t, beta in enumerate(cmp.BETAS):
        before = tests(previous["rows"][t])
        after = tests(candidate["rows"][t])
        entries = {}
        for name, old in before.items():
            new = after[name]
            delta = new_groups[t][name]-old_groups[t][name]
            old_error = old["mc_minus_finite"]["absolute"]
            new_error = new["mc_minus_finite"]["absolute"]
            se_ok = no_increase(new["se"], old["se"])
            error_ok = no_increase(new_error, old_error)
            if not se_ok:
                failed.append(f"{beta}.{name}.se")
            if not error_ok:
                failed.append(f"{beta}.{name}.finite_error")
            entries[name] = dict(previous_se=old["se"], candidate_se=new["se"],
                                 previous_abs_finite_error=old_error, candidate_abs_finite_error=new_error,
                                 delta=cmp.number(float(delta[0])), paired_se=cmp.number(float(mc.se(delta))),
                                 se_not_larger=se_ok, finite_error_not_larger=error_ok)
        rows.append(dict(beta=beta, items=entries))
    primary = {}
    for name in cmp.ENERGIES:
        old, new = previous["rows"][-1][name], candidate["rows"][-1][name]
        a, b = old["mc_minus_true"]["absolute"], new["mc_minus_true"]["absolute"]
        x, y = old["budget_absolute"], new["budget_absolute"]
        error_ok, budget_ok = no_increase(b, a), no_increase(y, x)
        if not error_ok:
            failed.append("primary."+name+".true_error")
        if not budget_ok:
            failed.append("primary."+name+".budget")
        primary[name] = dict(previous_abs_true_error=a, candidate_abs_true_error=b,
                             previous_budget_absolute=x, candidate_budget_absolute=y,
                             true_error_not_larger=error_ok, budget_not_larger=budget_ok)
    check(sum(len(row["items"]) for row in rows) == 18)
    return dict(previous=previous, candidate=candidate, paired_rows=rows, primary_true_checks=primary,
                finite_gate_pass=previous["finite_gate_pass"] and candidate["finite_gate_pass"],
                tolerance=TOL, precision_pass=not failed, failed_checks=failed,
                scope="Paired observations on this fixed ensemble only. No population variance ordering.")


def selftest():
    mc.selftest()
    cmp.selftest(5)
    raw = np.zeros(SHAPE)
    raw[:, :, :, 0, 0] = [[2., 1.], [1., 1.]]
    raw[:, :, :, 0, 1] = [[4., 3.], [3., 3.]]
    u = replicate_groups(raw)
    check(all(np.max(abs(g["gap"]-2)) < 1e-10 for g in u))
    perturbed = raw.copy()
    perturbed[:, :, :, 0, 1, 0, 0] += np.arange(mc.EDGES)[:, None, None]*1e-7
    v = replicate_groups(perturbed)
    check(mc.se(v[0]["E0"]-u[0]["E0"]) > 0)
    values = {key: cmp.energy_test(1., 1., 1e-5, 1.) for key in cmp.ENERGIES}
    values.update({key: {"entries": {name: cmp.finite_test(1., 1., 1e-5)
                                    for name, _, _ in cmp.UNIQUE}} for key in cmp.MATRICES})
    good = dict(rows=[copy.deepcopy(values), copy.deepcopy(values)],
                finite_gate_pass=True, primary_pass=True, energies_pass=True)
    same = compare_sets(good, good, u, u)
    check(same["precision_pass"] and same["paired_rows"][0]["items"]["gap"]["paired_se"] == 0)
    bad = copy.deepcopy(good)
    bad["rows"][0]["K"]["entries"]["DP"]["se"] += 2*TOL
    bad["rows"][1]["E1"]["mc_minus_true"]["absolute"] += 2*TOL
    bad["rows"][1]["gap"]["budget_absolute"] += 2*TOL
    bad["rows"][1]["G"]["entries"]["DD"]["mc_minus_finite"]["absolute"] += 2*TOL
    changed = compare_sets(good, bad, u, v)
    check(not changed["precision_pass"] and len(changed["failed_checks"]) == 4)


if __name__ == "__main__":
    check(sys.argv[-1] == "5")
    if sys.argv[1:-1] == ["--check"]:
        selftest()
        sys.exit(0)
    old, new, ed, previous = map(Path, sys.argv[1:-1])
    check(ed.is_file() and previous.is_file() and old.resolve() != new.resolve())
    check(Path.cwd().resolve() not in (old.resolve(), new.resolve(), ed.resolve().parent,
                                       previous.resolve().parent))
    common_paths(old, new)
    old_report, old_groups, previous_hash = load(old, ed, False, previous)
    new_report, new_groups, _ = load(new, ed, True)
    check(old_report["reference_sha256"] == new_report["reference_sha256"])
    result = compare_sets(old_report, new_report, old_groups, new_groups)
    result["same_path_bytes"] = True
    result["previous_comparison_sha256"] = previous_hash
    with open("paired.json", "x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, allow_nan=False)
