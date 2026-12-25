"""Sealed synthetic controls for direct.py and direct_verify.py.

No physical construction, sampling, reference calculation or production
execution. Repeated synthetic draws are read-only broadcast views.
The only persistent records are synthetic audit.json and raw.npz.
"""

import copy
import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np

import direct_verify as v


HERE = Path(__file__).resolve().parent
SCHEMA = "so3-direct-synthetic-fixture/1"
G, D, U = 64, 1536, 23
TOL = 1.e-10
LABEL = "dfixture"
KIND = "ordered_scalar_ritz_separation"


def _need(condition):
    if not condition:
        raise ArithmeticError("SYNTHETIC_INVARIANT")


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _sources():
    sources = v._source_hashes()
    sources["direct_fixture.py"] = _sha(Path(__file__))
    sources["direct_verify.py"] = _sha(Path(v.__file__))
    return sources


def _save(path, record):
    payload = json.dumps(
        record, sort_keys=True, separators=(",", ":"), allow_nan=False
    )
    path.write_text(payload + "\n", encoding="utf8")


def _decoded(obj):
    return json.loads(json.dumps(obj, allow_nan=False))


def _rejected(error, operation):
    try:
        operation()
    except error:
        return 1
    return 0


def _input(case):
    """Compact synthetic signed and absolute records.

    Row 0 is core. Rows 1..64 and 65..128 are the two strata.
    Columns are vac, phi, T and J in the producer's moment order.
    """
    x = np.zeros((1 + 2 * G, 2, 21), dtype=np.float64)
    first = x[1:G + 1, 0]
    second = x[G + 1:, 0]
    singular = case == 2
    b = 1. if singular else 2.

    x[0, 0, :6] = [1., 1., b, 0., 0., 1. if singular else 16.]
    first[:, 3:5] = [b, 1. if singular else 4.]

    x[0, 0, 6:9] = [1., 2., 5.]
    first[:, 9:11] = [5., 14.]
    second[:, 11] = 39.

    x[0, 0, 15:18] = [1., 2., 5.]
    first[:, 18:20] = [5., 14.]
    second[:, 20] = 64.

    first[:, 12] = 1.
    if singular:
        first[:, 13] = 3.
        first[:, 14] = 8.
        first[7, 14] += 65.
    else:
        first[:, 13] = 3. + case + (
            2 * (np.arange(G) % 2) - 1
        ) / 8.
        first[:, 14] = 32.

    x[:, 1] = np.abs(x[:, 0])

    # Core hides the concentrated sampled vac/22 contribution.
    x[0, 1, 5] = 128.
    x[8, 1, 5] = 128.

    # A second stratum hides the concentrated first J/22 stratum.
    x[8, 1, 20] = 128.
    x[G + 1:, 1, 20] = 128.
    return x


def _expand(x):
    """Build schema-correct artificial views without full draw storage."""
    raw = {}
    for p, start, width, nc in (("f", 0, 15, 1), ("j", 15, 6, 24)):
        sl = slice(start, start + width)
        core = np.zeros((nc, 2, width))
        core[0] = x[0, :, sl]
        raw[p + "0"] = core
        raw[p + "0keys"] = np.arange(nc, dtype=np.int64)

        for level in (1, 2):
            tag = p + str(level)
            i = 1 + (level - 1) * G
            part = x[i:i + G, :, sl]
            raw[tag] = np.broadcast_to(
                part[:, None, :, :], (G, D, 2, width)
            )
            ids = np.arange(G, dtype=np.int64) + 100 * level
            raw[tag + "keys"] = np.broadcast_to(ids[:, None], (G, D))
            raw[tag + "p"] = np.broadcast_to(
                np.float64(1. / G), (G, D)
            )
    return raw


def _audit_state():
    return {
        "sampled_portion": {},
        "supplemental_flags": [],
        "constant_sign_deletions": [],
        "rounding": {
            "rank_boundary": 0,
            "root_cluster": 0,
            "residual_near_zero": 0,
            "false_positive_se": 0,
        },
    }


def _mock(job, case, analysis, sources):
    """Transient fabricated metadata for the comparison API only.

    The digest identifies a compact synthetic input. No production
    summary, replay receipt or physical raw archive is created.
    """
    digest = hashlib.sha256(
        b"dfixture-input-v1\0" + _input(case).tobytes()
    ).hexdigest()
    result = {
        "schema": v.CFG["schema"],
        "label": job,
        "seed": v.CFG["streams"][job],
        "config": copy.deepcopy(v.CFG),
        "versions": list(v.VERSIONS),
        "threads": {k: os.environ.get(k) for k in v.THREADS},
        "status": "COMPLETE",
        "sources": {
            k: sources[k] for k in ("direct.py", "direct.json", "states.py")
        },
        "rng": copy.deepcopy(v.RNG),
        "raw": {
            "file": "raw.npz",
            "sha256": digest,
            "arrays": v._schema(),
        },
        "analysis": analysis,
    }
    for p, ncore in (("f", 1), ("j", 24)):
        result[p] = {
            "sizes": [ncore, G, G],
            "completed": [G, G],
            "replayed": True,
        }
    return result


def _vector(stat):
    return np.asarray([stat["value"]] + stat["delete"])


def _mass(obj):
    return [
        obj["effective_groups"],
        obj["max_group_share"],
        obj["max_draw_share"],
    ]


def _exercise(direct, raw, record):
    def check(name, got, ref, exact=False):
        a = np.asarray(got, dtype=np.float64)
        b = np.asarray(ref, dtype=np.float64)
        _need(name not in raw and name + "_ref" not in raw)
        raw[name] = a
        raw[name + "_ref"] = b
        ok = (
            a.shape == b.shape
            and np.isfinite(a).all()
            and np.isfinite(b).all()
        )
        if ok:
            if exact:
                ok = np.array_equal(a, b)
            else:
                ok = np.all(
                    np.abs(a - b) <= TOL * np.maximum(1., np.abs(b))
                )
        record["checks"][name] = {
            "exact": bool(exact), "ok": bool(ok)
        }
        _need(ok)

    cfg = direct.CFG
    _need(
        cfg == v.CFG and (v.G, v.D, v.U) == (G, D, U)
        and cfg["groups"] == G and cfg["draws_per_stratum"] == D
    )

    # An ordinary binary64 reduction of this constant sequence rounds.
    leaf = .1
    full = math.nextafter(leaf, 0.)
    values = np.full(G + 1, leaf)
    values[0] = full
    raw["precision_input"] = values
    a, b = direct.stats(values, cfg), v._jack(values)
    bias = (G - 1) * (leaf - full)
    check("precision", [
        values[1:].mean() != leaf,
        a["se"], b["se"], a["jack_bias"], b["jack_bias"],
        a["group"], b["group"], a["max_delete"], b["max_delete"],
    ], [
        1, 0, 0, bias, bias, 0, 0, leaf - full, leaf - full,
    ], True)

    # A single draw fails the draw limit while passing group limits.
    spike = np.zeros((G, D, 2))
    spike[:, 13, :] = [-1., 1.]
    spike[7, 13, :] = [-2., 2.]
    raw["spike_compact"] = spike[:, 13, :].copy()
    screen = v._sample_screen([(1, spike)], True)
    tiny = {
        "f0": np.zeros((1, 2, 1)),
        "f1": spike[..., None],
        "f2": np.broadcast_to(0., (G, D, 2, 1)),
    }
    _, producer = direct.moment(tiny, "f", 0, cfg)
    check("draw_only", _mass(screen) + _mass(producer),
          [65. ** 2 / 67., 2. / 65., 2. / 65.] * 2)
    check("draw_flags", [
        "CONCENTRATION" in producer["flags"],
        screen["flags"] == ["SAMPLED_CONCENTRATION"],
        screen["max_group"], *screen["max_draw"],
        screen["sign"], screen["negative_mass_fraction"],
    ], [1, 1, 7, 1, 7, 13, -1, 1], True)
    del tiny, spike

    support = {
        "f": {1: {1, 2, 3, 4}, 2: {2, 4}},
        "j": {1: {1, 2}, 2: {2}},
    }
    analyses = []
    for case in range(3):
        tag = "c" + str(case) + "_"
        x = _input(case)
        raw[tag + "input"] = x
        data = _expand(x)
        analysis = _decoded(direct.analyse(data))
        analyses.append(analysis)
        summary = _mock("dmain", case, analysis, record["sources"])
        v._meta("dmain", summary)
        audit = _audit_state()
        v._analysis(data, summary, support, audit)

        estimates = analysis["estimates"]
        roots = analysis["roots"]
        table = analysis["tables"]["vac2"]
        scalar = estimates["S2"]
        t = estimates["T1"]
        singular = case == 2
        check(tag + "ranks", table["ranks"],
              np.full(G + 1, 1 if singular else 2), True)
        check(tag + "availability", [
            table["available"],
            len(roots["vac2"]),
            scalar["kind"] == KIND,
            scalar["status"] == "MISSING",
            "value" in scalar,
            estimates["vac2"]["status"] == "MISSING",
            estimates["J2"]["status"] == "MISSING",
            estimates["phi2"]["status"] == "MISSING",
            t["status"] == "MISSING",
            "RANK_LOSS" in table["flags"],
            all(audit["checks"].values()),
            audit["rounding"]["false_positive_se"],
        ], [
            not singular, 0 if singular else 2, 1, singular,
            not singular, singular, singular, singular, 0,
            singular, 1, 0,
        ], True)

        if not singular:
            check(tag + "scalar", [
                _vector(estimates["vac2"]), _vector(scalar),
            ], np.full((2, G + 1), np.array([[U], [2 * U]])))
            check(tag + "flat", [
                scalar["se"], scalar["jack_bias"],
                "NO_STOCHASTIC_VARIATION" in scalar["flags"],
                "S2/NO_EMPIRICAL_DELETE_SPREAD"
                in audit["supplemental_flags"],
                scalar["status"] == "UNRESOLVED",
            ], [0, 0, 1, 1, 1], True)

        # Independently remove each complete group from the compact input.
        rows = x[1:G + 1, 0, 13:15]
        means = [rows.mean(axis=0)]
        means.extend(
            np.delete(rows, i, axis=0).mean(axis=0) for i in range(G)
        )
        m, q = np.asarray(means).T
        check(tag + "t_gap", _vector(t), U * (m - 1.))
        check(tag + "t_se", t["se"],
              0. if singular else U / (8. * math.sqrt(G - 1)))
        root = roots["T1"][0]
        check(tag + "t_r2", _vector(root["residual2"]),
              U ** 2 * (q - m ** 2))
        check(tag + "t_negative", [
            root["negative_full"],
            root["negative_groups"] == ([7] if singular else []),
            root["residual"] is None,
            "NEGATIVE_RESIDUAL2" in root["flags"],
            t["status"] == "TRIAL_ONLY",
            "NO_STOCHASTIC_VARIATION" in t["flags"],
        ], [0, 1, singular, singular, not singular, singular], True)

        phi = roots["phi2"]
        check(tag + "negative_r2", [
            _vector(r["residual2"]) for r in phi
        ], np.full((2, G + 1), -U ** 2))
        check(tag + "negative_flags", [
            r["negative_full"] and r["residual"] is None
            and r["negative_groups"] == list(range(G))
            and "NEGATIVE_RESIDUAL2" in r["flags"] for r in phi
        ], [1, 1], True)

        vac = audit["sampled_portion"]["vac/22"]
        current = audit["sampled_portion"]["J/22"]
        mv = analysis["moments"]["vac"]["22"]
        mj = analysis["moments"]["J"]["22"]
        diluted = [65. ** 2 / 67., 2. / 65., 1. / (65. * D)]
        concentrated = [1., 1., 1. / D]
        check(tag + "mass", [
            _mass(mv), _mass(vac["all"]), _mass(vac["1"]),
            _mass(mj), _mass(current["all"]), _mass(current["1"]),
        ], [
            diluted, concentrated, concentrated,
            diluted, diluted, concentrated,
        ])
        check(tag + "mass_flags", [
            "CONCENTRATION" in mv["flags"],
            "CONCENTRATION" in mj["flags"],
            "SAMPLED_CONCENTRATION" in vac["all"]["flags"],
            "SAMPLED_MASS_LOST_ON_DELETION" in vac["all"]["flags"],
            "SAMPLED_CONCENTRATION" in current["1"]["flags"],
            bool(current["all"]["flags"]),
            vac["2"]["status"] == "NO_OBSERVED_MASS",
            audit["sampled_portion"]["vac/11"]["2"]["status"]
            == "STRUCTURAL_ZERO",
            "J/22/1/SAMPLED_CONCENTRATION"
            in audit["supplemental_flags"],
            "vac/22/all/SAMPLED_CONCENTRATION"
            in audit["supplemental_flags"],
            vac["all"]["max_group"], *current["1"]["max_draw"],
        ], [0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 7, 1, 7, 0], True)
        check(tag + "sampled", [
            vac["all"]["signed"], vac["all"]["absolute"],
            current["all"]["signed"], current["all"]["absolute"],
            current["all"]["sign"],
            current["all"]["negative_mass_fraction"],
        ], [0., 2., 64., 130., 32. / 65., 33. / 130.])

        if case == 0:
            short = dict(data)
            short["f1"] = data["f1"][:-1]
            bad = copy.deepcopy(summary)
            bad["analysis"]["roots"]["T1"][0]["residual2"]["value"] += 1.
            check("raw_rejections", [
                _rejected(ValueError, lambda: direct.analyse(short)),
                _rejected(ValueError, lambda: direct.moment(
                    short, "f", 3, cfg
                )),
                _rejected(v.AuditFailure, lambda: v._analysis(
                    data, bad, support, _audit_state()
                )),
            ], [1, 1, 1], True)
        del data

    for k, (left, right) in enumerate(((0, 1), (0, 2), (2, 0))):
        pair = {
            job: _mock(job, case, analyses[case], record["sources"])
            for job, case in (("dmain", left), ("drep", right))
        }
        result = _decoded(direct.aggregate(pair))
        _need(result == direct.compare(pair["dmain"], pair["drep"]))
        validated = v.check_combined(pair, result)
        z = result["estimates"]
        s, t, core = z["S2"], z["T1"], z["vac1"]
        missing = k != 0
        tag = "p" + str(k) + "_"
        check(tag + "states", [
            validated, result["pooled"],
            s["kind"] == KIND, s["status"] == "MISSING",
            s["replication_checked"], s["stochastic_replication"],
            "difference" in s, "MISSING" in s["flags"],
            s["dmain"]["status"] == "MISSING",
            s["drep"]["status"] == "MISSING",
            t["replication_checked"], t["stochastic_replication"],
            "REPLICA_DISCREPANCY" in t["flags"],
            "NO_STOCHASTIC_VARIATION" in t["flags"],
            t["status"] == "UNRESOLVED",
            core["replication_checked"], core["stochastic_replication"],
            "CORE_DISCREPANCY" in core["flags"],
        ], [
            1, 0, 1, missing, not missing, 0, not missing, missing,
            left == 2, right == 2, 1, not missing,
            not missing, missing, 1, 1, 0, 0,
        ], True)
        se = U / (8. * math.sqrt(G - 1)) * math.sqrt(1 if missing else 2)
        delta = 0. if missing else -float(U)
        floor = TOL * U * (2 if missing else 3)
        check(tag + "numeric", [
            t["difference"], t["combined_se"], t["roundoff"],
            t["limit"], t["discrepancy_se"],
            core["difference"], core["combined_se"],
        ], [delta, se, floor, 4 * se + floor, abs(delta) / se, 0., 0.])

        forged = copy.deepcopy(result)
        forged["estimates"]["T1"]["difference"] += 1.
        embedded = copy.deepcopy(result)
        embedded["estimates"]["T1"]["drep"]["delete"][7] += 1.
        duplicate = copy.deepcopy(pair)
        duplicate["drep"]["raw"]["sha256"] = pair["dmain"]["raw"]["sha256"]
        check(tag + "reject", [
            _rejected(v.AuditFailure, lambda: v.check_combined(pair, forged)),
            _rejected(v.AuditFailure, lambda: v.check_combined(pair, embedded)),
            _rejected(ValueError, lambda: direct.compare(duplicate)),
        ], [1, 1, 1], True)

        if k == 1:
            fake = copy.deepcopy(pair)
            fake["drep"]["analysis"]["estimates"]["T1"]["se"] = 1.
            changed = direct.compare(fake)
            item = changed["estimates"]["T1"]
            check("flat_positive_se", [
                item["stochastic_replication"],
                "NO_STOCHASTIC_VARIATION" in item["flags"],
                _rejected(v.AuditFailure, lambda: v.check_combined(
                    fake, changed
                )),
            ], [0, 1, 1], True)


def run(label, out):
    out = Path(out)
    if (label != LABEL or not out.is_dir() or out.is_symlink()
            or any(out.iterdir())):
        raise ValueError("FIXTURE_BOUNDARY")

    path = out / "audit.json"
    record = {
        "schema": SCHEMA,
        "label": LABEL,
        "status": "FAILED",
        "synthetic_only": True,
        "physical_data": False,
        "production_replay": False,
        "tolerance": TOL,
        "checks": {},
    }
    _save(path, record)
    raw = {}
    failed = True
    try:
        record["sources"] = _sources()
        direct = v._runtime({"sources": v._source_hashes()})
        record["versions"] = list(v.VERSIONS)
        _exercise(direct, raw, record)
        _need(_sources() == record["sources"])
        _need(all(np.isfinite(a).all() for a in raw.values()))
        failed = False
    except BaseException as exc:
        record["error"] = type(exc).__name__
    finally:
        archive = out / "raw.npz"
        np.savez(archive, **raw)
        record["raw_sha256"] = _sha(archive)
        record["arrays"] = {
            k: [list(a.shape), a.dtype.str] for k, a in raw.items()
        }
        if not failed:
            record["status"] = "COMPLETE"
        _save(path, record)
    if failed:
        raise ArithmeticError("SEALED_SYNTHETIC_FIXTURE_FAILED")
