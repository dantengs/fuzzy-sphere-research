"""Synthetic regression for direct_join reporting. No physical inputs."""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import direct_join as j

JOBS = ("dmain", "drep")
NAMES = ("vac2", "J2", "phi2", "S2", "T1", "vac1", "J1", "phi1")
T, U, M = STATES = ("TRIAL_ONLY", "UNRESOLVED", "MISSING")
ROOTS = (
    [["vac2", 0]], [["J2", 0], ["vac2", 0]],
    [["phi2", 0], ["vac2", 0]], [["vac2", 1], ["vac2", 0]],
    [["T1", 0], ["vac1", 0]], [["vac1", 0]],
    [["J1", 0], ["vac1", 0]], [["phi1", 0], ["vac1", 0]],
)
DISPLAY = {
    "SAMPLED_CONCENTRATION": "CONCENTRATION",
    "NO_SAMPLED_MASS": "NO_MASS",
    "SAMPLED_MASS_LOST_ON_DELETION": "NO_MASS",
    "IDENTICAL_SIGNED_DELETIONS": "NO_STOCHASTIC_VARIATION",
    "NO_EMPIRICAL_DELETE_SPREAD": "NO_STOCHASTIC_VARIATION",
}

def need(ok):
    if not ok:
        raise ArithmeticError("SYNTHETIC_JOIN_INVARIANT")

def design():
    routes = {}
    for label in NAMES[:5]:
        targets = NAMES[:4] if label == "vac2" else (label,)
        routes[label + "/NO_EMPIRICAL_DELETE_SPREAD"] = targets
        if label == "S2":
            continue
        keys = ("00", "01", "11") if label == "T1" else ("11", "12", "22")
        for key in keys:
            prefix = label[:-1] + "/" + key + "/"
            routes[prefix + "IDENTICAL_SIGNED_DELETIONS"] = targets
            for level in ("1", "2", "all"):
                for code in tuple(DISPLAY)[:3]:
                    routes[prefix + level + "/" + code] = targets
    need(len(routes) == 125 and sum(map(len, routes.values())) == 218)
    return routes

def original(mixed):
    pairs = {}
    for k in NAMES:
        a, b = (dict(status=T, flags=[], value=0.) for _ in JOBS)
        absent = mixed and k == "J2"
        negative = mixed and k == "phi2"
        far = mixed and k == "T1"
        flags = []
        if absent:
            a = dict(status=M, flags=["RANK_LOSS"])
            flags = ["MISSING", "dmain/RANK_LOSS"]
        if negative:
            a.update(status=U, flags=["NEGATIVE_RESIDUAL2"])
            flags = ["dmain/NEGATIVE_RESIDUAL2", "dmain/UNRESOLVED"]
        if far:
            a["value"] = -9.
            flags = ["REPLICA_DISCREPANCY"]
        p = dict(dmain=a, drep=b, flags=flags, replication_checked=not absent,
                 stochastic_replication=k in NAMES[:5] and not absent,
                 status=M if absent else U if flags else T)
        if not absent:
            p.update(difference=a["value"], limit=1.)
        pairs[k] = p
    return dict(pooled=False, estimates=pairs)

def summary(negative):
    roots = []
    for i in range(2):
        value = -3. if negative and i == 0 else 4.
        deleted = [4.] * 64
        if negative:
            deleted[7] = -8.
        roots.append(dict(
            residual2=dict(value=value, se=.5, delete=deleted),
            residual=None if negative else dict(value=2., se=.125),
            negative_full=value < 0, negative_groups=[7] if negative else [],
            flags=["NEGATIVE_RESIDUAL2"] if negative else []))
    return dict(f={}, j={}, analysis=dict(unit=1, moments={}, tables={},
                                          roots={"phi2": roots}))

def proof(flags):
    return dict(supplemental_flags=list(flags), sampled_portion={},
                constant_sign_deletions=["T/01"], rounding={}, checks={},
                replayed={}, core_replayed={})

def mark(obj, extra, visible):
    old = obj["status"]
    obj.update(original_status=old, supplemental_flags=sorted(extra),
               status=U if old == T and extra else old,
               flags=sorted(set(obj["flags"]).union(visible)))

def exercise(routes, lanes, mixed, raw):
    inputs = original(mixed)
    compact = copy.deepcopy(inputs)
    inputs["estimates"]["vac1"]["dmain"]["delete"] = [0.] * 64
    expected = copy.deepcopy(inputs)
    proofs = {job: proof(fs) for job, fs in zip(JOBS, lanes)}
    summaries = {job: summary(mixed and job == "dmain") for job in JOBS}
    constants = {job: ["J/22"] for job in JOBS}
    baseline = copy.deepcopy((inputs, summaries, proofs, constants))
    result = j.make_report(inputs, summaries, proofs, constants)
    need((inputs, summaries, proofs, constants) == baseline)
    need(result["original_comparison"] == compact and result["pooled"] is False)
    mapped, signed, rows = {}, [], []
    for job, fs in zip(JOBS, lanes):
        mapped[job] = j.dependencies(proofs[job])
        want = {k: sorted(f for f in fs if k in routes[f]) for k in NAMES}
        d = result["diagnostics"][job]
        need(mapped[job] == want == d["flags_by_estimate"])
        need(d["supplemental_flags"] == list(fs))
        need(d["constant_sign_deletions"] == ["T/01"])
        need(d["constant_signed_deletions"] == ["J/22"])
        if mixed:
            for root in d["roots"]["phi2"]:
                r, norm = root["residual2"], root["residual"]
                need("delete" not in r and root["norm_available"] == (norm is not None))
                need(root["negative_groups"] == ([7] if job == "dmain" else []))
                signed.append([r["value"], r["se"], root["negative_full"],
                               root["minimum_deleted_residual2"],
                               root["minimum_deleted_residual2_group"],
                               norm is not None, norm["value"] if norm else -1.,
                               norm["se"] if norm else -1.])
    if mixed:
        raw["routing"] = np.array([[f in mapped["dmain"][k] for k in NAMES]
                                   for f in sorted(routes)], dtype=np.uint8)
        raw["signed"] = np.asarray(signed, dtype="<f8")
    for k, required in zip(NAMES, ROOTS):
        p = expected["estimates"][k]
        p["required_roots"] = required
        extra, visible = [], []
        for job in JOBS:
            fs = mapped[job][k]
            shown = ["supplemental/" + f + "/" + DISPLAY[f.split("/")[-1]]
                     for f in fs]
            mark(p[job], fs, shown)
            extra.extend(job + "/" + f for f in fs)
            visible.extend(job + "/" + f for f in shown)
            if p[job]["status"] == U:
                visible.append(job + "/UNRESOLVED")
        mark(p, extra, visible)
        checked, spread = p["replication_checked"], p["stochastic_replication"]
        p["evidence"] = dict(comparison_performed=checked,
            nonconstant_independent_spread=spread,
            within_replica_limit=abs(p["difference"]) <= p["limit"] if checked else None,
            supplemental_pass=not extra, screened_stochastic_replication=spread and p["status"] == T,
            certifies_physical_spectrum=False)
        q = result["estimates"][k]
        objects = [q[job] for job in JOBS] + [q]
        e = q["evidence"]
        rows.append([STATES.index(x["original_status"]) for x in objects] +
                    [STATES.index(x["status"]) for x in objects] +
                    [bool(x["supplemental_flags"]) for x in objects] +
                    [e["comparison_performed"], e["nonconstant_independent_spread"],
                     2 if e["within_replica_limit"] is None else e["within_replica_limit"],
                     e["supplemental_pass"], e["screened_stochastic_replication"]])
    need(j.wire(result["estimates"]) == j.wire(expected["estimates"]))
    return rows

def rejections():
    def rejects(code, operation):
        try:
            operation()
        except j.JoinFailure as exc:
            return exc.args == (code,)
        return False
    bad = [("vac/11/1/BAD", "SUPPLEMENTAL_CODE"),
           ("vac1/NO_EMPIRICAL_DELETE_SPREAD", "POINT_FLAG_ORIGIN"),
           ("vac/02/1/NO_SAMPLED_MASS", "MOMENT_FLAG_ORIGIN"),
           ("J/11/1/IDENTICAL_SIGNED_DELETIONS", "SIGNED_FLAG_ORIGIN"),
           ("T/00/0/SAMPLED_CONCENTRATION", "WEIGHT_FLAG_ORIGIN")]
    tests = [rejects(code, lambda: j.dependencies(proof([flag]))) for flag, code in bad]
    for status, pair, code in (("INVALID", T, "UNKNOWN_STATUS"),
                               (U, T, "UNPROPAGATED_FAILURE"),
                               (M, U, "MISSING_PROMOTION")):
        obj = original(False)
        obj["estimates"]["vac2"]["dmain"]["status"] = status
        obj["estimates"]["vac2"]["status"] = pair
        tests.append(rejects(code, lambda: j.make_report(
            obj, {x: summary(False) for x in JOBS},
            {x: proof([]) for x in JOBS}, {x: [] for x in JOBS})))
    return np.asarray(tests, dtype=np.uint8)

def run(label, out):
    out = Path(out)
    need(label == "jfixture" and out.is_dir() and not out.is_symlink() and not any(out.iterdir()))
    meta = dict(schema="so3-join-fixture/1", label=label, status="FAILED",
                synthetic_only=True, physical_data=False, production_replay=False)
    raw = {}
    try:
        snap = j.snapshot()
        need(j.verify._runtime({"sources": snap["producer"]}) is j.direct)
        routes = design()
        paths = sorted(routes)
        meta.update(paths=paths, labels=list(NAMES), versions=list(j.verify.VERSIONS),
                    sources={**snap["producer"], "direct_join.py": snap["join"],
                             "direct_verify.py": snap["validator"], "join_fixture.py": j.sha(__file__)})
        cases = [([], [])] + [([f], []) for f in paths] + [([], [f]) for f in paths]
        rows = [exercise(routes, lanes, False, raw) for lanes in cases]
        rows.append(exercise(routes, (paths, paths), True, raw))
        raw["states"] = np.asarray(rows, dtype=np.uint8)
        raw["rejected"] = rejections()
        need(raw["rejected"].all() and raw["routing"].sum() == 218 and j.snapshot() == snap)
        meta["status"] = "COMPLETE"
    finally:
        with (out / "raw.npz").open("xb") as stream:
            np.savez(stream, **raw)
        meta["raw_sha256"] = hashlib.sha256((out / "raw.npz").read_bytes()).hexdigest()
        (out / "audit.json").write_bytes(j.wire(meta) + b"\n")
