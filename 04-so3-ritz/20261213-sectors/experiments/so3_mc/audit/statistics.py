"""Result-blind recomputation from the first round's group sums. Run with python -B.

Only hashes, record counts, and named PASS/FAIL checks are emitted. The old
analysis, sampler and ED modules are never imported. Inputs are pinned to Git
objects, including a second snapshot preceding the comparison to the spectrum.
The default verifies the existing receipt byte for byte. --write-receipt can
also create a missing receipt for a successful audit, never overwrite one.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import subprocess
import sys
import warnings
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PREFIX = "experiments/so3_mc/"
STUDY = ROOT / PREFIX
RAW = STUDY / "round1"
FINAL = "cd5e4b86f66c4237dd7ec211f984aff3bdf8811f"
FIRST = "bb60be3b1b1b1c0dea06a8cd7a7cb04f37a9a413"
VMC = ("vac", "J", "phi", "T")
AF = ("vac", "J", "phi")
PRIMARY = (0.16, 0.24)

# Comparison tolerances specified independently of the archived results.
# Stored Gram entries were rounded to binary64 at accumulation. Near a null
# residual the subtraction is followed by a square root. The bias includes
# a factor of (number of groups - 1) multiplying a float64 difference.
VMC_TOL = 1e-8
RESIDUAL_TOL = 1e-6
FIELD_TOL = 5e-11
mp.mp.dps = 50


def stable_sum(values):
    return math.fsum(float(v) for v in values)


def summary(replicas):
    """First entry uses every group. Subsequent entries omit each whole group."""
    count = len(replicas) - 1
    full = replicas[0]
    centre = stable_sum(replicas[1:]) / count
    ss = stable_sum((x - centre)**2 for x in replicas[1:])
    return (full, math.sqrt((count-1) * ss / count), (count-1)*(centre-full))


def spectra(moment, n, d, cutoff):
    """Independent multiprecision solve of the projected B pencil, then shift.

    G_ij = <B^i v,B^j v>. A coefficient vector c has B image (0,c).
    In sampled data <B^i v,B^(j+1)v> need not be symmetric. Project the
    symmetric part, while computing residuals with the full (d+1) Gram.
    """
    size = 2*n-1
    scales = [mp.sqrt(moment[i, i]) for i in range(d)]
    metric = mp.matrix(d)
    insertion = mp.matrix(d)
    for i in range(d):
        for j in range(d):
            norm = scales[i] * scales[j]
            metric[i, j] = moment[i, j] / norm
            insertion[i, j] = (moment[i+1, j] + moment[i, j+1]) / (2*norm)
    lam, axes = mp.eigsy(metric)
    keep = [j for j in range(d) if lam[j] > lam[d-1] * cutoff]
    rotate = mp.matrix(d, len(keep))
    for k, j in enumerate(keep):
        rotate[:, k] = axes[:, j] / mp.sqrt(lam[j])
    energy, vectors = mp.eigsy(rotate.T * insertion * rotate)
    roots = []
    for k in range(len(keep)):
        a = rotate * vectors[:, k]
        error = mp.matrix(d+1, 1)
        for j in range(d):
            c = a[j] / scales[j]
            error[j+1] += c
            error[j] -= energy[k] * c
        delta = (error.T * moment[:d+1, :d+1] * error)[0]
        if delta < -mp.mpf("1e-8"):
            raise ValueError
        roots.append((float(size * (2 + energy[k])), float(size*mp.sqrt(max(0, delta)))))
    return roots, list(map(float, lam))


def variational(data, n, cfg):
    """Re-solve each reduced problem and pair vacuum and target estimates."""
    groups = cfg["groups"]
    width = cfg["depth"] + 1
    if data.shape != (groups, len(VMC), width, width):
        raise ValueError
    if not np.allclose(data, data.swapaxes(-1, -2), rtol=1e-13, atol=1e-15):
        raise ValueError
    if np.any(np.linalg.eigvalsh(data)[..., 0] < -1e-12 * np.trace(data, axis1=-2, axis2=-1)):
        raise ValueError
    out, diagnostics = {}, {}
    for channel, values in zip(VMC, data.transpose(1, 0, 2, 3)):
        grams = [mp.matrix(a.tolist()) for a in values]
        total = sum(grams, mp.matrix(width))
        # A common normalization of a Gram matrix cancels in the pencil.
        replicas = [total] + [total - a for a in grams]
        for d in range(1, width):
            series = [spectra(m, n, d, cfg["rank_cut"]) for m in replicas]
            samples = [x[0] for x in series]
            ranks = [len(x) for x in samples]
            diagnostics[d, channel] = dict(ranks=sorted(set(ranks)), metric=series[0][1],
                                            energies=[e for e, r in samples[0]],
                                            residual=[r for e, r in samples[0]])
            for k, name in enumerate(("vac", "S") if channel == "vac" else (channel,)):
                row = out[d, name] = dict(rank=ranks[0], stable=len(set(ranks)) == 1)
                if not row["stable"] or k >= ranks[0]:
                    continue
                energies = [x[k][0] for x in samples]
                row.update(samples=energies, energy=summary(energies),
                           residual=summary([x[k][1] for x in samples]))
    for (d, name), row in out.items():
        vac = out[d, "vac"]
        if "samples" in row and "samples" in vac:
            row["gap"] = summary([a-b for a, b in zip(row["samples"], vac["samples"])])
    return out, diagnostics


def all_means(values):
    return [stable_sum(values) / len(values)] + [
        stable_sum(np.delete(values, i))/(len(values)-1) for i in range(len(values))
    ]


def endpoint(data, cfg):
    """Ratios use pooled original moments and identical omitted groups."""
    reals, imags, mod, negatives, peak = data.T
    amp = all_means(reals)
    weight = all_means(mod)
    sign = [x / w for x, w in zip(amp, weight)]
    ess = stable_sum(mod)**2 / stable_sum(mod*mod)
    share = max(mod) / stable_sum(mod)
    imag = max(abs(imags) / mod)
    a, sa, _ = summary(amp)
    s, ss, _ = summary(sign)
    checks = dict(positive=min(amp) > 0,
                  snr=a >= cfg["min_snr"]*sa,
                  sign=s >= cfg["min_snr"]*ss,
                  ess=ess >= cfg["min_ess_fraction"]*len(mod),
                  share=share <= cfg["max_share"], imag=imag <= 1e-8)
    return dict(amp=summary(amp), weight=summary(weight), sign=summary(sign),
                samples=amp, negative=summary(all_means(negatives)),
                peak=max(peak), ess=ess, share=share, imag=imag, checks=checks)


def auxiliary(data, diag, cfg):
    times = [0.] + cfg["theta"]
    groups = cfg["groups"]
    if data.shape != (groups, len(times)-1, len(AF), 5) or diag.shape != data.shape[:2]+(3,):
        raise ValueError
    if not (np.all(data[..., 2] > 0) and np.all(data[..., 2] <= data[..., 4]*(1+1e-13))
            and np.all(np.hypot(data[..., 0], data[..., 1]) <= data[..., 2]*(1+1e-13))
            and np.all((data[..., 3] >= 0) & (data[..., 3] <= 1))):
        raise ValueError
    if not (np.all(diag[..., 0] > 0) and np.all((diag[..., 1] >= 1) & (diag[..., 1] <= cfg["walkers"]))
            and np.all((diag[..., 2] >= 0) & (diag[..., 2] <= 1e-8))):
        raise ValueError
    points, slopes = {}, {}
    for i, theta in enumerate(times):
        for k, name in enumerate(AF):
            if i == 0:
                points[theta, name] = dict(samples=[1.]*(groups+1), checks={})
            else:
                points[theta, name] = endpoint(data[:, i-1, k], cfg)
        if i == 0:
            continue
        t0 = times[i-1]
        for name in AF[1:]:
            ends = [points[t, c] for t in (t0, theta) for c in ("vac", name)]
            checks = [e["checks"] for e in ends]
            row = slopes[t0, theta, name] = dict(checks=checks, good=all(all(x.values()) for x in checks))
            if all(x.get("positive", True) for x in checks):
                replicas = []
                for a0, b0, a1, b1 in zip(*(e["samples"] for e in ends)):
                    change = math.fsum((math.log(b0), -math.log(a0), math.log(a1), -math.log(b1)))
                    replicas.append(change / (theta - t0))
                row["slope"] = summary(replicas)
    return points, slopes



def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def git(*args):
    return subprocess.check_output(["git", "--no-replace-objects", "-C", str(ROOT), *args],
                                   stderr=subprocess.DEVNULL)


def frozen(path, commit=FINAL):
    return git("cat-file", "blob", commit+":"+PREFIX+path)


def unique(items):
    obj = dict(items)
    if len(items) != len(obj):
        raise ValueError
    return obj


def read_json(blob):
    return json.loads(blob, object_pairs_hook=unique)


def near(a, b, tol=FIELD_TOL):
    a, b = float(a), float(b)
    return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=tol, abs_tol=tol)


def match_stats(estimate, triple, tolerance, groups):
    return (set(estimate) == {"value", "se", "jack_bias"}
            and near(estimate["value"], triple[0], tolerance)
            and near(estimate["se"], triple[1], tolerance)
            and near(estimate["jack_bias"], triple[2], tolerance * (groups-1)))


def flag_set(checks):
    reasons = set()
    for test in checks:
        if not test:
            continue
        if not test["positive"]:
            reasons.add("NONPOSITIVE")
        if not (test["snr"] and test["sign"]):
            reasons.add("LOW_SIGNAL")
        if not (test["ess"] and test["share"]):
            reasons.add("CONCENTRATION")
        if not test["imag"]:
            reasons.add("IMAGINARY")
    return reasons


def self_test():
    # Synthetic two-mode measure, with a third Krylov vector linearly dependent.
    v = mp.matrix([[1, 0, 0, 0], [1, 1, 1, 1]])
    roots, _ = spectra(v.T*v, 3, 3, 1e-9)
    if len(roots) != 2 or not near(roots[0][0], 10) or not near(roots[1][0], 15):
        raise ValueError
    if not all(near(a,b) for a,b in zip(summary([2.,2.5,2.,1.5]), (2., math.sqrt(1./3), 0.))):
        raise ValueError
    cfg = dict(groups=16, theta=[.125, .25], walkers=16, min_snr=5, min_ess_fraction=.5, max_share=.1)
    data = np.zeros((16, 2, 3, 5))
    diag = np.ones((16, 2, 3))
    diag[..., 2] = 0
    for i, t in enumerate(cfg["theta"]):
        data[:, i, :, 0] = np.arange(10,26)[:, None] * np.exp(-t*np.arange(1,4))
    data[..., 2] = data[..., 4] = data[..., 0]
    _, slopes = auxiliary(data, diag, cfg)
    if not all(s["good"] and near(s["slope"][0], AF.index(c))
               and near(s["slope"][1], 0) for (_, _, c), s in slopes.items()):
        raise ValueError
    data[:, 0, 1, 0] *= -1
    _, slopes = auxiliary(data, diag, cfg)
    if any(s["good"] != (c == "phi") for (_,_,c), s in slopes.items()):
        raise ValueError


class Evidence:
    def __init__(self):
        self.checks = {}
        self.counts = {}
        self.hashes = {"script": digest(Path(__file__).read_bytes())}

    def check(self, name, ok):
        if not ok:
            self.checks[name] = "FAIL"
        else:
            self.checks.setdefault(name, "PASS")

    def add(self, name, count=1):
        self.counts[name] = self.counts.get(name, 0) + int(count)

    def archive(self, path, original=False):
        blob = frozen(path)
        self.hashes[path] = digest(blob)
        self.check("worktree_mirrors_archive",
                   (STUDY/path).read_bytes().replace(b"\r\n", b"\n") == blob.replace(b"\r\n", b"\n"))
        if original:
            first = frozen(path, FIRST)
            self.hashes["first/"+path] = digest(first)
            self.check("first_and_final_identical", first == blob)
        return blob

    def result(self):
        return {"status": "FAIL" if "FAIL" in self.checks.values() else "PASS",
                "checks": self.checks, "counts": self.counts, "sha256": self.hashes,
                "commits": {"first": FIRST, "published": FINAL}}


def inventory(report):
    git("merge-base", "--is-ancestor", FIRST, FINAL)
    report.check("first_is_ancestor", True)
    report.check("first_snapshot_without_reference",
                 not git("ls-tree", "-r", "--name-only", FIRST, "--", PREFIX+"round1/reference.json",
                         PREFIX+"reference.py", PREFIX+"round1/tables/"))
    plan = read_json(report.archive("plan.json", True))
    report.archive("plan.md", True)
    report.check("scope", plan["n"] == [3, 4] and plan["g"] == 1 and plan["vmc"]["depth"] == 4
                 and plan["fields"]["steps"] == [.04, .02]
                 and tuple(plan["fields"]["theta"][1:3]) == PRIMARY)
    before = read_json(report.archive("round1/inputs.json", True))
    done = read_json(report.archive("round1/complete.json", True))
    report.check("plan_and_run_metadata", before["plan"] == plan and before["runs"] == []
                 and dict(done, runs=[]) == before)
    for src in ("plan.md", "plan.json", "sample.py", "fields.py", "states.py", "analyse.py"):
        b = frozen(src, FIRST)
        report.check("source_binding", done["sources"][src] in
                     {digest(b), digest(b.replace(b"\n", b"\r\n"))})
    jobs = {(n, "vmc", 0) for n in plan["n"]}
    jobs |= {(n, "fields", dt) for n in plan["n"] for dt in plan["fields"]["steps"]}
    run = unique([((e["n"], e["method"], e["dt"]), e) for e in done["runs"]])
    expected = {f"{m}_n{n}_{round(h*10000)}.npz" for n, m, h in jobs}
    report.check("run_set", set(run) == jobs and {p.name for p in RAW.glob("*.npz")} == expected)
    return plan, run


def recompute(report, plan, runs):
    vm, af = {}, {}
    for (n, method, step), entry in runs.items():
        name = f"{method}_n{n}_{round(step*10000)}.npz"
        report.check("channel_order_and_replay_record",
                     entry["file"] == name and entry["replay"] is True and
                     entry["channels"] == list(VMC if method == "vmc" else AF))
        raw = (RAW/name).read_bytes()
        report.hashes[name] = digest(raw)
        if report.hashes[name] != entry["sha256"]:
            raise ValueError
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            if sorted(f.files) != ["data", "diag"]:
                raise ValueError
            data, diag = f["data"], f["diag"]
        if not all(x.dtype == np.float64 and np.isfinite(x).all() for x in (data, diag)):
            raise ValueError
        if method == "vmc":
            if diag.shape != (plan["vmc"]["groups"], 0):
                raise ValueError
            vm[n] = variational(data, n, plan["vmc"])
            report.add("vmc_groups", len(data))
            report.add("generalized_eigenproblems", (len(data)+1)*len(VMC)*plan["vmc"]["depth"])
        elif method == "fields":
            af[n, step] = (*auxiliary(data, diag, plan["fields"]), float(diag[..., 2].max()))
            report.add("field_groups", len(data))
        else:
            raise ValueError
        report.add("raw_files")
    return vm, af



def check_vmc(report, cfg, n, solved, rows):
    recomputed, diagnostics = solved
    blocks = unique([(r["depth"], r) for r in rows])
    report.check("depth_set", set(blocks) == set(range(1, cfg["depth"]+1)))
    expected = {}
    for d, block in blocks.items():
        report.check("vmc_channels", set(block["diagnostics"]) == set(VMC))
        for name in VMC:
            ours = diagnostics[d, name]
            theirs = block["diagnostics"][name]
            report.check("retained_ranks", ours["ranks"] == theirs["ranks"])
            for col, tol in (("energies", VMC_TOL), ("metric", FIELD_TOL), ("residual", RESIDUAL_TOL)):
                report.check(col, len(ours[col]) == len(theirs[col])
                             and all(near(a, b, tol) for a, b in zip(ours[col], theirs[col])))
            report.add("ritz_roots", len(ours["energies"]))
        labels = set()
        for name in (*VMC, "S"):
            row = recomputed[d, name]
            if "gap" not in row:
                continue
            label, field = ("E0", "energy") if name == "vac" else (name, "gap")
            labels.add(label)
            item = block["estimates"].get(label, {})
            report.check("paired_estimate_se_bias", match_stats(item, row[field], VMC_TOL, cfg["groups"]))
            expected[n, d, label] = item, row
            report.add("vmc_estimates")
        report.check("vmc_estimate_set", labels == set(block["estimates"]))
    return expected


def check_fields(report, cfg, n, step, solved, table):
    points, slopes, err = solved
    report.check("field_diagnostic", table["max_metric_error"] == err)
    intervals = unique([((r["left"], r["right"]), r) for r in table["slopes"]])
    report.check("interval_set", set(intervals) == {(a,b) for a,b,c in slopes})
    amps, gaps = {}, {}
    for (t0, t1), row in intervals.items():
        report.check("field_channels", set(row["points"]) == set(AF) and set(row["gaps"]) == set(AF[1:]))
        for name in AF:
            ours = points[t1, name]
            item = row["points"][name]
            for key, attr in (("amplitude", "amp"), ("sign", "sign")):
                report.check("field_"+key, match_stats(item[key], ours[attr], FIELD_TOL, cfg["groups"]))
            report.check("field_diagnostics",
                         near(item["effective_groups"], ours["ess"]) and near(item["max_share"], ours["share"])
                         and near(item["negative_fraction"], ours["negative"][0])
                         and near(item["max_relative_imag"], ours["imag"]))
            report.check("endpoint_screen", sorted(item["flags"]) == sorted(flag_set([ours["checks"]])))
            amps[n, step, t1, name] = item
            report.add("field_amplitudes")
        for name in AF[1:]:
            ours = slopes[t0, t1, name]
            item = row["gaps"][name]
            if ours["good"]:
                ok = match_stats(item, ours["slope"], FIELD_TOL, cfg["groups"])
            else:
                ok = item == {"flags": sorted(flag_set(ours["checks"]))}
            report.check("paired_slope_or_reason", ok)
            gaps[n, step, t0, t1, name] = item
            report.add("field_slopes")
    return amps, gaps


def estimate_audit(report, plan, runs, vm, af):
    # This load happens after all independent estimates and screens have been frozen in memory.
    archive = report.archive("round1/estimates.json", True)
    recorded = read_json(archive)
    report.check("estimate_run_set", set(recorded) == {Path(e["file"]).stem for e in runs.values()})
    energy, points, slopes = {}, {}, {}
    for n, solved in vm.items():
        rows = recorded[f"vmc_n{n}_0"]
        energy.update(check_vmc(report, plan["vmc"], n, solved, rows))
    for (n, dt), solved in af.items():
        table = recorded[f"fields_n{n}_{round(10000*dt)}"]
        a, g = check_fields(report, plan["fields"], n, dt, solved, table)
        points.update(a)
        slopes.update(g)
    reference = read_json(report.archive("round1/reference.json"))
    report.check("reference_bound_to_estimates", reference["estimates_sha256"] == digest(archive.replace(b"\r\n", b"\n")))
    return energy, points, slopes, reference


def table(report, name, labels, rows):
    """Require a bijection, including suppressed rows, and all specified columns."""
    data = report.archive("round1/tables/"+name+".csv").decode("utf-8-sig")
    reader = csv.DictReader(io.StringIO(data))
    columns = set(labels) | set(next(iter(rows.values())))
    report.check(name+"_columns", len(reader.fieldnames) == len(columns) and set(reader.fieldnames) == columns)
    seen = set()
    for item in reader:
        key = tuple(item[k] for k in labels)
        report.check(name+"_unique", key not in seen)
        seen.add(key)
        if key not in rows:
            continue
        row = rows[key]
        for col, value in row.items():
            actual = item[col]
            if value is None:
                ok = actual == ""
            elif isinstance(value, str):
                ok = actual == value
            elif col in ("z", "continuous", "step_reference", "step_minus_continuous", "projection",
                         "mean", "sd", "mean_se", "mean_minus_basis", "mean_minus_ed", "fraction_in_one_se"):
                ok = near(actual, value)
            elif col == "residual":
                ok = near(actual, value, RESIDUAL_TOL)
            else:
                ok = float(actual) == value
            report.check(name+"_cells", ok)
            report.add("csv_cells")
    report.check(name+"_records", seen == set(rows))
    report.add(name+"_records", len(seen))


def table_controls():
    """Reject deleted, duplicated, and edited records in an in-memory fixture."""
    expected = {("a",): {"se": .125, "flags": ""}, ("b",): {"se": None, "flags": "LOW_SIGNAL"}}
    header, first, second = b"key,se,flags\n", b"a,0.125,\n", b"b,,LOW_SIGNAL\n"
    for body, should_pass in ((first+second, True), (first, False), (first+second+second, False),
                              (first.replace(b"125", b"250")+second, False), (first+b"b,,\n", False)):
        case = Evidence()
        case.archive = lambda _: header+body
        table(case, "fixture", ("key",), expected)
        if (case.result()["status"] == "PASS") != should_pass:
            raise ValueError


def reference_targets(ref, label, depth):
    # Frozen reference values are only used for checking transcription and
    # arithmetic. This script does not certify or reconstruct the ED itself.
    vacuum = ref["blocks"]["vac"]
    e0 = vacuum["ritz"][depth-1][0]
    if label == "E0":
        return e0, vacuum["lowest"]
    block = vacuum if label == "S" else ref["blocks"][label]
    return block["ritz"][depth-1][int(label == "S")] - e0, ref["gaps"][label]


def check_calibration(report, plan, reference):
    """Cross-foot the ancillary CSV from stored per-trial results only."""
    rows = {}
    for method, file, key in (("uniform", "repetitions/repeat.json", "results"),
                              ("walk", "importance/walk.json", "trials")):
        src = read_json(report.archive("round1/"+file))
        report.check("calibration_plan", src["plan"] == plan)
        for n in plan["n"]:
            trials = src[str(n)][key]
            if method == "walk":
                trials = [t["estimates"] for t in trials]
            labels = {"E0", "S", "J", "phi", "T"}
            report.check("trial_labels", all(set(t) == labels for t in trials))
            for name in labels:
                vals = [t[name]["value"] for t in trials]
                errors = [t[name]["se"] for t in trials]
                count = len(trials)
                mean = stable_sum(vals) / count
                target, exact = reference_targets(reference[str(n)], name, plan["vmc"]["depth"])
                covered = sum(abs(x-target) <= se for x, se in zip(vals, errors))
                rows[str(n), method, name] = dict(runs=count, mean=mean,
                    sd=math.sqrt(stable_sum((x-mean)**2 for x in vals)/(count-1)),
                    mean_se=stable_sum(errors)/count, mean_minus_basis=mean-target,
                    mean_minus_ed=mean-exact, fraction_in_one_se=covered/count)
    table(report, "calibration", ("n", "method", "name"), rows)


def published_tables(report, plan, energy, points, slopes, reference):
    gaps, amps, intervals = {}, {}, {}
    for (n, d, label), (item, solved) in energy.items():
        finite, exact = reference_targets(reference[str(n)], label, d)
        gaps[str(n), str(d), label] = dict(**item, rank=solved["rank"], residual=solved["residual"][0],
            same_basis=finite, ed=exact, sampling_error=item["value"]-finite,
            truncation=finite-exact, total_error=item["value"]-exact)
    table(report, "gaps", ("n", "depth", "name"), gaps)
    times = [0.] + plan["fields"]["theta"]
    for (n, dt, t, label), item in points.items():
        step = reference[str(n)]["finite"][str(dt)][label][times.index(t)]
        a = item["amplitude"]
        amps[str(n), str(dt), str(t), label] = dict(**a, step_reference=step,
            z=(a["value"]-step)/a["se"], sign=item["sign"]["value"], sign_se=item["sign"]["se"],
            ess=item["effective_groups"], max_share=item["max_share"], flags="|".join(item["flags"]))
    table(report, "amplitudes", ("n", "dt", "theta", "name"), amps)
    for (n, dt, t0, t1, label), item in slopes.items():
        r = reference[str(n)]
        def log_change(path):
            i, j = times.index(t0), times.index(t1)
            return math.fsum((math.log(path[label][i]), -math.log(path[label][j]),
                              math.log(path["vac"][j]), -math.log(path["vac"][i]))) / (t1-t0)
        step = log_change(r["finite"][str(dt)])
        cont = log_change(r["paths"])
        exact = r["gaps"][label]
        value, se = item.get("value"), item.get("se")
        intervals[str(n), str(dt), str(t0), str(t1), label] = dict(value=value, se=se,
            flags="|".join(item.get("flags", [])), step_reference=step,
            z=None if value is None else (value-step)/se, continuous=cont, ed_gap=exact,
            step_minus_continuous=step-cont, projection=cont-exact)
    table(report, "slopes", ("n", "dt", "left", "right", "name"), intervals)
    check_calibration(report, plan, reference)
    return intervals



def panel_rows(blob):
    for line in blob.decode("utf-8-sig").splitlines():
        line = line.strip()
        if line.startswith("|") and line.endswith("|"):
            yield [c.strip() for c in line[1:-1].split("|")]


def plain(cell):
    return re.sub(r"[\s$*'{}]", "", cell).replace("−", "-").replace(r"\pm", "±")


def as_pair(value, se, places):
    return f"{value:.{places}f}±{se:.{places}f}"


def displayed(cell, expected):
    token = plain(cell)
    return bool(re.fullmatch(r"-?\d+\.\d{4,}", token)) and token == format(expected, "."+str(len(token.split(".")[1]))+"f")


def published_panels(report, plan, vm, af, intervals, reference):
    old = frozen("README.md")
    report.hashes["README.md"] = digest(old)
    path = STUDY / "RESULTS.md"
    if not path.is_file():
        path = STUDY / "README.md"
    report.check("report_copy", old.replace(b"\r\n", b"\n") == path.read_bytes().replace(b"\r\n", b"\n"))
    vmc_labels = {r"E_0":"E0", r"J_\mu":"J", r"\phi":"phi", r"T_\mu\nu":"T", "S":"S"}
    short_labels = {r"J_\mu":"J", "J":"J", r"\phi":"phi", "φ":"phi", "phi":"phi"}
    depth = plan["vmc"]["depth"]
    main, fields = [], []
    for cells in panel_rows(old):
        if len(cells) == 5:
            math_labels = re.findall(r"\$([^$]+)\$", cells[0])
            if len(math_labels) != 1 or plain(math_labels[0]) not in vmc_labels:
                continue
            label = vmc_labels[plain(math_labels[0])]
            main.append(label)
            for k, n in enumerate(plan["n"]):
                source, field = ("vac", "energy") if label == "E0" else (label, "gap")
                val, se, _ = vm[n][0][depth, source][field]
                _, truth = reference_targets(reference[str(n)], label, depth)
                report.check("main_table_mc", plain(cells[1+2*k]) == as_pair(val, se, 6))
                report.check("main_table_reference", displayed(cells[2+2*k], truth))
                report.add("main_table_records")
        elif len(cells) == 7 and plain(cells[0]) in {str(n) for n in plan["n"]}:
            if plain(cells[1]) not in short_labels:
                continue
            n, label = int(plain(cells[0])), short_labels[plain(cells[1])]
            fields.append((n, label))
            for k, dt in enumerate(plan["fields"]["steps"]):
                key = (str(n), str(dt), str(PRIMARY[0]), str(PRIMARY[1]), label)
                row = intervals[key]
                own = af[n, dt][1][PRIMARY[0], PRIMARY[1], label]
                report.check("primary_table_mc", own["good"] and
                             plain(cells[2+2*k]) == as_pair(*own["slope"][:2], 4))
                report.check("primary_table_reference", displayed(cells[3+2*k], row["step_reference"])
                             and displayed(cells[6], row["continuous"]))
                report.add("primary_table_records")
    report.check("main_table_set", main == list(vmc_labels.values()))
    report.check("primary_table_set", sorted(fields) == sorted((n, c) for n in plan["n"] for c in AF[1:]))


def audit():
    report = Evidence()
    stage = "synthetic_controls"
    try:
        self_test()
        report.check(stage, True)
        stage = "table_tamper_controls"
        table_controls()
        report.check(stage, True)
        stage = "history"
        plan, runs = inventory(report)
        report.check(stage, True)
        stage = "raw_group_reconstruction"
        vm, af = recompute(report, plan, runs)
        report.check(stage, True)
        stage = "historical_estimates"
        energy, points, slopes, reference = estimate_audit(report, plan, runs, vm, af)
        report.check(stage, True)
        stage = "csv_reconciliation"
        intervals = published_tables(report, plan, energy, points, slopes, reference)
        report.check(stage, True)
        stage = "report_reconciliation"
        published_panels(report, plan, vm, af, intervals, reference)
        report.check(stage, True)
    except Exception:
        # Deliberately do not include repr(exc), input data, or a traceback.
        report.check(stage, False)
    return report.result()


def verify_receipt(path, result, create=False):
    encoded = (json.dumps(result, indent=2, sort_keys=True)+"\n").encode()
    if create and result["status"] == "PASS":
        try:
            with path.open("xb") as out:
                out.write(encoded)
        except FileExistsError:
            pass
    return path.is_file() and path.read_bytes() == encoded


def main():
    if sys.argv[1:] not in ([], ["--write-receipt"]):
        raise ValueError
    with open(os.devnull, "w") as sink, redirect_stderr(sink), redirect_stdout(sink):
        warnings.simplefilter("error")
        result = audit()
        matched = verify_receipt(HERE / "statistics_receipt.json", result, create=bool(sys.argv[1:]))
    for check, status in result["checks"].items():
        print(check, status)
    for name, count in result["counts"].items():
        print(name, count)
    print("receipt_consistency", "PASS" if matched else "FAIL")
    passed = matched and result["status"] == "PASS"
    print("PASS" if passed else "FAIL")
    return int(not passed)


if __name__ == "__main__":
    try:
        code = main()
    except Exception:
        print("FAIL")
        code = 1
    raise SystemExit(code)
