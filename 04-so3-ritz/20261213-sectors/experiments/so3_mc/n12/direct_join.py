"""Sealed, nonselective join of the two audited N=12 direct streams.

Python 3.9.25. Import only inside the pinned report worker.
No sampling, sparse construction, reference calculation or console output.
"""

import copy
import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np

import direct
import direct_verify as verify


HERE = Path(__file__).resolve().parent
JOBS = ("dmain", "drep")
SEEDS = {"dmain": 4122127301, "drep": 4122127302}
G = 64
D = 1536
N = 12
LABELS = ("vac2", "J2", "phi2", "S2", "T1",
          "vac1", "J1", "phi1")
PRIMARY = list(LABELS[:5])

SPECS = {
    "vac1": ("vac1", 0, None),
    "vac2": ("vac2", 0, None),
    "J1": ("J1", 0, "vac1"),
    "J2": ("J2", 0, "vac2"),
    "phi1": ("phi1", 0, "vac1"),
    "phi2": ("phi2", 0, "vac2"),
    "S2": ("vac2", 1, "vac2"),
    "T1": ("T1", 0, "vac1"),
}

LONG = ("00", "01", "02", "11", "12", "22")
SHORT = ("00", "01", "11")
LAYOUT = {
    "vac": ("f", 0, LONG),
    "phi": ("f", 6, LONG),
    "T": ("f", 12, SHORT),
    "J": ("j", 0, LONG),
}

# The dependency includes the insertion check and residual diagnostics.
CHANNEL_TARGETS = {
    "vac": ("vac2", "J2", "phi2", "S2"),
    "J": ("J2",),
    "phi": ("phi2",),
    "T": ("T1",),
}
POINT_TARGETS = {
    "vac2": ("vac2", "J2", "phi2", "S2"),
    "J2": ("J2",),
    "phi2": ("phi2",),
    "S2": ("S2",),
    "T1": ("T1",),
}

# Keep exact proof codes in supplemental_flags. The last path component
# of flags is a compatible display category for display_direct.NOTES.
DISPLAY = {
    "SAMPLED_CONCENTRATION": "CONCENTRATION",
    "NO_SAMPLED_MASS": "NO_MASS",
    "SAMPLED_MASS_LOST_ON_DELETION": "NO_MASS",
    "IDENTICAL_SIGNED_DELETIONS": "NO_STOCHASTIC_VARIATION",
    "NO_EMPIRICAL_DELETE_SPREAD": "NO_STOCHASTIC_VARIATION",
}

CHECKS = (
    "moment_reduction", "all_group_deletions", "analytic_ritz",
    "signed_residuals", "rank_and_order", "bounded_weight_diagnostics",
    "reported_flags", "selection",
)

PROOF_KEYS = {
    "schema", "status", "phase", "label", "scope",
    "seeds", "replayed", "core_replayed", "sampled_portion",
    "supplemental_flags", "constant_sign_deletions", "rounding",
    "node", "slurm_node", "slurm_job_id", "producer_node_binding",
    "certifies_physical_spectrum", "summary_sha256", "raw_sha256",
    "sources", "validator_sha256", "configuration_sha256",
    "array_sha256", "checks", "verification_only",
}


class JoinFailure(Exception):
    """Fixed identifiers only."""


def need(condition, code):
    if not condition:
        raise JoinFailure(code)


def wire(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"),
        allow_nan=False,
    ).encode("utf8")


def same(actual, expected, code):
    need(wire(actual) == wire(expected), code)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def byte_hash(data):
    return hashlib.sha256(data).hexdigest()


def save(path, value):
    data = wire(value) + b"\n"
    with path.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    digest = byte_hash(data)
    need(sha(path) == digest, "OUTPUT_DIGEST")
    return digest


def inventory(inputs, out):
    expected = set(JOBS) | {"proof_" + j for j in JOBS}
    need(set(inputs) == expected, "INPUT_LABELS")
    paths = {}
    roots = {out.resolve()}
    identities = set()

    for alias in sorted(expected):
        folder = Path(inputs[alias])
        need(folder.is_dir() and not folder.is_symlink(), "INPUT_DIRECTORY")
        root = folder.resolve()
        need(root not in roots, "DIRECTORY_ALIAS")
        need(
            all(not root.is_relative_to(p) and not p.is_relative_to(root)
                for p in roots),
            "NESTED_INPUT_DIRECTORY",
        )
        roots.add(root)

        names = (
            {"audit.json"} if alias.startswith("proof_")
            else {"raw.npz", "summary.json"}
        )
        need({p.name for p in folder.iterdir()} == names, "INPUT_FILES")
        paths[alias] = {}
        for name in sorted(names):
            p = folder / name
            need(
                p.is_file() and not p.is_symlink()
                and p.resolve().parent == root,
                "INPUT_FILE_TYPE",
            )
            st = p.stat()
            identity = (st.st_dev, st.st_ino)
            need(st.st_size > 0 and identity not in identities, "FILE_ALIAS")
            identities.add(identity)
            paths[alias][name] = p
    return paths


def hashes(paths):
    return {
        alias: {name: sha(p) for name, p in files.items()}
        for alias, files in paths.items()
    }


def snapshot():
    need(
        Path(direct.__file__).resolve() == HERE / "direct.py"
        and Path(verify.__file__).resolve() == HERE / "direct_verify.py"
        and Path(direct.states.__file__).resolve()
        == HERE.parent / "states.py",
        "IMPORT_ORIGIN",
    )
    need(
        not {"reference", "dqcp_v2.ed", "dqcp_v2.operators"}
        .intersection(sys.modules),
        "REFERENCE_IMPORT",
    )
    same(direct.CFG, verify.CFG, "CONFIGURATION")
    same(direct.CFG["streams"], SEEDS, "STREAM_CONFIGURATION")
    need(
        direct.CFG["n"] == N and direct.CFG["groups"] == G
        and direct.CFG["draws_per_stratum"] == D,
        "DESIGN",
    )
    same(verify.SPECS, SPECS, "ESTIMATE_DEFINITIONS")
    same(verify.LAYOUT, LAYOUT, "MOMENT_LAYOUT")
    same(verify.PRIMARY, PRIMARY, "PRIMARY")
    need(set(direct.JOBS) == set(JOBS), "PRODUCER_JOBS")
    for p in (Path(__file__), Path(verify.__file__)):
        need(p.is_file() and not p.is_symlink(), "SOURCE_PATH")
    return {
        "producer": verify._source_hashes(),
        "validator": sha(Path(verify.__file__)),
        "join": sha(Path(__file__)),
        "configuration": byte_hash(wire(verify.CFG)),
    }


def seed_map(job):
    return {
        p + str(level): [
            [SEEDS[job], N, current, level, g] for g in range(G)
        ]
        for current, p in enumerate(("f", "j"))
        for level in (1, 2)
    }


def proof_metadata(job, s, a, digest, sources):
    verify._meta(job, s)
    need(verify._runtime(s) is direct, "RUNTIME")
    need(type(a) is dict and set(a) == PROOF_KEYS, "PROOF_SCHEMA")

    for field, value in (
        ("schema", "so3-direct-independent-audit/1"),
        ("status", "PASS"),
        ("phase", "COMPLETE"),
        ("label", job),
        ("scope", "single_stream_raw_and_statistics"),
        ("verification_only", True),
        ("certifies_physical_spectrum", False),
        ("producer_node_binding", "dispatcher_receipt_required"),
        ("summary_sha256", digest[job]["summary.json"]),
        ("raw_sha256", digest[job]["raw.npz"]),
        ("sources", sources["producer"]),
        ("validator_sha256", sources["validator"]),
        ("configuration_sha256", sources["configuration"]),
        ("checks", {k: True for k in CHECKS}),
        ("seeds", seed_map(job)),
        ("replayed", {k: G for k in ("f1", "f2", "j1", "j2")}),
        ("core_replayed", {"f": 1, "j": 24}),
    ):
        same(a[field], value, "PROOF_METADATA")

    same(s["sources"], sources["producer"], "PRODUCER_DIGEST")
    same(s["raw"]["sha256"], a["raw_sha256"], "RAW_BINDING")
    same(s["seed"], SEEDS[job], "JOB_SEED")
    same(s["config"], verify.CFG, "SUMMARY_CONFIGURATION")

    for k in ("node", "slurm_node", "slurm_job_id"):
        need(
            a[k] is None or (type(a[k]) is str and bool(a[k])),
            "SCHEDULER_METADATA",
        )

    limits = {
        "rank_boundary": 3 * (G + 1),
        "root_cluster": 3 * (G + 1),
        "residual_near_zero": 10 * (G + 1),
        "false_positive_se": 0,
    }
    r = a["rounding"]
    need(type(r) is dict and set(r) == set(limits), "ROUNDING_LAYOUT")
    for k, maximum in limits.items():
        need(
            type(r[k]) is int and 0 <= r[k] <= maximum,
            "ROUNDING_COUNTER",
        )


def check_separation(summaries, audits, digest):
    seen = set()
    for job in JOBS:
        for tag, collection in audits[job]["seeds"].items():
            need(len(collection) == G, "SEED_COUNT")
            for key in collection:
                key = tuple(key)
                need(key not in seen, "SEED_CROSSOVER")
                seen.add(key)
    need(len(seen) == 2 * 4 * G, "SEED_COVERAGE")

    for name in ("raw.npz", "summary.json"):
        need(
            digest["dmain"][name] != digest["drep"][name],
            "IDENTICAL_INPUT",
        )
    need(
        digest["proof_dmain"]["audit.json"]
        != digest["proof_drep"]["audit.json"],
        "IDENTICAL_PROOF",
    )
    a, b = (summaries[j] for j in JOBS)
    for key in ("sources", "config", "versions", "rng"):
        same(a[key], b[key], "CROSS_STREAM_METADATA")
    for p in ("f", "j"):
        same(a[p], b[p], "CROSS_STREAM_PARTITION")
    same(a["raw"]["arrays"], b["raw"]["arrays"], "CROSS_STREAM_SCHEMA")


def sampled_layout():
    result = {}
    for channel, (p, offset, order) in LAYOUT.items():
        for index, key in enumerate(order):
            if channel != "T" and key[0] == "0":
                continue
            column = (3 if channel == "T" else 0) + int(key[0])
            result[channel + "/" + key] = (p, offset + index, column)
    return result


def support_from_proof(a):
    """Recover only the audited structural support, never infer it from hits."""
    layout = sampled_layout()
    screens = a["sampled_portion"]
    need(
        type(screens) is dict and set(screens) == set(layout),
        "SAMPLED_MOMENT_COVERAGE",
    )
    support = {p: {1: set(), 2: set()} for p in ("f", "j")}
    seen = {}

    for name, (p, _, column) in layout.items():
        entries = screens[name]
        need(set(entries) == {"1", "2", "all"}, "SCREEN_COVERAGE")
        possible = []
        for level in (1, 2):
            active = entries[str(level)]["left_support"]
            need(type(active) is bool, "SUPPORT_TYPE")
            address = (p, level, column)
            if address in seen:
                need(seen[address] == active, "SHARED_LEFT_COLUMN")
            seen[address] = active

            # Stratum two excludes the first derivative and stress seed.
            if level == 2 and column in (1, 3):
                need(not active, "STRUCTURAL_SUPPORT")
            if active:
                support[p][level].add(column)
            possible.append(active)

        same(
            entries["all"]["left_support"],
            any(possible),
            "COMBINED_SUPPORT",
        )

    # Each sampled stratum has an active proposal column. Column zero
    # belongs exclusively to the core.
    need(1 in support["j"][1], "CURRENT_MIDDLE_SUPPORT")
    need(2 in support["j"][2], "CURRENT_OUTER_SUPPORT")
    need(bool(support["f"][1] & {1, 3}), "SCALAR_MIDDLE_SUPPORT")
    need(bool(support["f"][2] & {2, 4}), "SCALAR_OUTER_SUPPORT")
    return support


def independent_screen(parts, possible):
    """Rebuild sampled-only mass diagnostics from every weighted draw."""
    ld = np.longdouble
    group_mass = np.zeros(G, dtype=ld)
    group_net = np.zeros(G, dtype=ld)
    maximum = -1.
    location = None

    for level, rows in parts:
        signed = rows[:, :, 0]
        mass = rows[:, :, 1]
        need(signed.shape == mass.shape == (G, D), "SCREEN_AXES")
        if not possible:
            need(
                not np.any(mass) and not np.any(signed),
                "STRUCTURAL_ZERO_LEAKAGE",
            )
        group_mass += np.sum(mass, axis=1, dtype=ld)
        group_net += np.sum(signed, axis=1, dtype=ld)
        flat = int(np.argmax(mass))
        value = float(mass.flat[flat])
        if value > maximum:
            maximum = value
            location = [level, flat // D, flat % D]

    total = np.sum(group_mass, dtype=ld)
    net = np.sum(group_net, dtype=ld)
    row = {
        "left_support": possible,
        "absolute": float(total / (G * D)),
        "signed": float(net / (G * D)),
        "flags": [],
    }
    if not possible:
        row["status"] = "STRUCTURAL_ZERO"
        return row
    if total == 0:
        row.update(status="NO_OBSERVED_MASS", flags=["NO_SAMPLED_MASS"])
        return row

    shares = group_mass / total
    peak = int(np.argmax(shares))
    eff = float(1 / np.sum(shares * shares, dtype=ld))
    gs = float(shares[peak])
    ds = float(ld(maximum) / total)
    ratio = float(net / total)
    need(
        all(math.isfinite(v) for v in (eff, gs, ds, ratio))
        and 1 - 1.e-10 <= eff <= G + 1.e-10
        and 0 <= ds <= gs + 1.e-12
        and abs(ratio) <= 1 + 1.e-10,
        "SCREEN_INVARIANTS",
    )
    row.update(
        status="OBSERVED",
        effective_groups=eff,
        max_group_share=gs,
        max_group=peak,
        max_draw_share=ds,
        max_draw=location,
        sign=ratio,
        negative_mass_fraction=(1 - ratio) / 2,
    )
    cfg = verify.CFG
    if (
        eff < cfg["min_group_fraction"] * G
        or gs > cfg["max_group_share"]
        or ds > cfg["max_draw_share"]
    ):
        row["flags"].append("SAMPLED_CONCENTRATION")
    if np.any(total - group_mass <= 0):
        row["flags"].append("SAMPLED_MASS_LOST_ON_DELETION")
    return row


def flat(stat):
    x = stat["delete"]
    need(len(x) == G, "DELETION_COUNT")
    return all(v == x[0] for v in x[1:])


def check_moments(raw, s, proof, support):
    scratch = {
        "sampled_portion": {},
        "supplemental_flags": [],
        "constant_sign_deletions": [],
    }
    moments = s["analysis"]["moments"]
    constant_signed = []

    for channel, (p, offset, order) in LAYOUT.items():
        expected = {}
        values = {}
        for index, key in enumerate(order):
            values[key], expected[key] = verify._moment(
                raw, p, offset + index, key, channel, support, scratch
            )
            item = expected[key]
            if item["sampled"] and flat(item):
                constant_signed.append(channel + "/" + key)
                need(item["se"] == 0., "CONSTANT_SIGNED_SE")

        if channel != "T":
            check = verify._jack(values["11"] - values["02"])
            tol = verify.CFG["roundoff"] * max(
                1., abs(float(values["11"][0])),
                abs(float(values["02"][0])),
            )
            limit = verify.CFG["max_check_se"] * check["se"] + tol
            check.update(tolerance=float(tol), limit=float(limit))
            if abs(check["value"]) > limit:
                check["flags"].append("INSERTION_IDENTITY")
            expected["11_minus_02"] = check

        verify._match(moments[channel], expected, "RAW_MOMENT_REDUCTION")

    rebuilt = {}
    flags = []
    for name, (p, index, column) in sampled_layout().items():
        parts = [
            (k, raw[p + str(k)][:, :, :, index]) for k in (1, 2)
        ]
        screens = {}
        for level, part in parts:
            screens[str(level)] = independent_screen(
                [(level, part)], column in support[p][level]
            )
        screens["all"] = independent_screen(
            parts, any(column in support[p][k] for k in (1, 2))
        )
        rebuilt[name] = screens
        for tag, screen in screens.items():
            flags.extend(
                name + "/" + tag + "/" + code
                for code in screen["flags"]
            )

        channel, key = name.split("/")
        item = moments[channel][key]
        if "sign" in item and flat(item):
            flags.append(name + "/IDENTICAL_SIGNED_DELETIONS")

    verify._match(
        proof["sampled_portion"], rebuilt, "SAMPLED_SCREEN_REBUILD"
    )
    verify._match(
        scratch["sampled_portion"], rebuilt, "VALIDATOR_SCREEN_REBUILD"
    )
    same(
        sorted(scratch["constant_sign_deletions"]),
        proof["constant_sign_deletions"],
        "CONSTANT_SIGN_RECORD",
    )
    same(
        sorted(set(scratch["supplemental_flags"])),
        sorted(set(flags)),
        "MOMENT_FLAG_REBUILD",
    )

    for label, row in s["analysis"]["estimates"].items():
        if row["status"] != "MISSING" and row["sampled"] and flat(row):
            need(row["se"] == 0., "CONSTANT_ESTIMATE_SE")
            flags.append(label + "/NO_EMPIRICAL_DELETE_SPREAD")

    same(
        proof["supplemental_flags"],
        sorted(set(flags)),
        "SUPPLEMENTAL_FLAG_COVERAGE",
    )
    return sorted(constant_signed)


def check_roots(analysis):
    """Verify rank availability, input ordering and residual presentation."""
    for label, table in analysis["tables"].items():
        channel = label[:-1]
        depth = int(label[-1])
        order = (
            SHORT if channel == "T"
            else ("00", "01", "02", "12", "22")[:2 * depth + 1]
        )
        same(table["channel"], channel, "TABLE_CHANNEL")
        same(table["depth"], depth, "TABLE_DEPTH")
        same(table["order"], order, "TABLE_ORDER")
        same(
            table["sampled"], channel == "T" or depth == 2,
            "TABLE_VARIATION",
        )
        moments = analysis["moments"][channel]
        matrix = np.column_stack([
            verify._vector(moments[k]) for k in order
        ])
        same(table["full_and_delete"], matrix.tolist(), "TABLE_MOMENTS")

        metrics = table["metric"]
        need(len(metrics) == G + 1, "METRIC_COUNT")
        ranks = []
        invalid = []
        for row, eig in zip(matrix, metrics):
            bad = bool(np.any(row[:2 * depth:2] <= 0.))
            invalid.append(bad)
            if bad:
                same(eig, [], "INVALID_METRIC")
                ranks.append(0)
            else:
                need(
                    len(eig) == depth and eig == sorted(eig)
                    and all(type(x) is float and math.isfinite(x)
                            for x in eig),
                    "METRIC_LAYOUT",
                )
                ranks.append(sum(
                    x > verify.CFG["rank_cut"] * eig[-1] for x in eig
                ))
        same(table["ranks"], ranks, "METRIC_RANK")
        same(table["invalid_diagonal"], invalid, "METRIC_DIAGONAL")
        available = all(r == depth for r in ranks)
        same(table["available"], available, "TABLE_AVAILABILITY")

        controls = list(order)
        if depth == 2:
            controls += ["11", "11_minus_02"]
        flags = [
            key + "/" + f for key in controls
            for f in moments[key]["flags"]
        ]
        if not available:
            flags.append("RANK_LOSS")
        if any(invalid):
            flags.append("NONPOSITIVE_METRIC_DIAGONAL")
        same(table["flags"], sorted(set(flags)), "TABLE_FLAGS")

        roots = analysis["roots"][label]
        need(len(roots) == (depth if available else 0), "ROOT_COUNT")
        previous = None
        for index, root in enumerate(roots):
            same(root["index"], index, "ROOT_INDEX")
            e = verify._vector(root["energy"])
            r2 = verify._vector(root["residual2"])
            need(
                e.shape == r2.shape == (G + 1,)
                and np.isfinite(e).all() and np.isfinite(r2).all(),
                "ROOT_VALUES",
            )
            if previous is not None:
                need(np.all(e >= previous), "ROOT_ORDER")
            previous = e
            negative = r2 < 0.
            same(root["negative_full"], bool(negative[0]), "RESIDUAL_SIGN")
            same(
                root["negative_groups"],
                np.flatnonzero(negative[1:]).tolist(),
                "RESIDUAL_DELETIONS",
            )
            reasons = list(flags)
            for key in ("energy", "residual2"):
                reasons.extend(key + "/" + f for f in root[key]["flags"])
            if np.any(negative):
                need(root["residual"] is None, "INVALID_RESIDUAL_NORM")
                reasons.append("NEGATIVE_RESIDUAL2")
            else:
                need(root["residual"] is not None, "MISSING_RESIDUAL_NORM")
                verify._match(
                    root["residual"],
                    verify._jack(np.sqrt(r2), table["sampled"]),
                    "RESIDUAL_NORM",
                )
                reasons.extend(
                    "residual/" + f for f in root["residual"]["flags"]
                )
            same(root["flags"], sorted(set(reasons)), "ROOT_FLAGS")


def dependencies(proof):
    result = {label: [] for label in LABELS}
    for flag in proof["supplemental_flags"]:
        parts = flag.split("/")
        code = parts[-1]
        need(code in DISPLAY, "SUPPLEMENTAL_CODE")
        if code == "NO_EMPIRICAL_DELETE_SPREAD":
            need(
                len(parts) == 2 and parts[0] in POINT_TARGETS,
                "POINT_FLAG_ORIGIN",
            )
            targets = POINT_TARGETS[parts[0]]
        else:
            name = "/".join(parts[:2])
            need(name in sampled_layout(), "MOMENT_FLAG_ORIGIN")
            if code == "IDENTICAL_SIGNED_DELETIONS":
                need(len(parts) == 3, "SIGNED_FLAG_ORIGIN")
            else:
                need(
                    len(parts) == 4 and parts[2] in ("1", "2", "all"),
                    "WEIGHT_FLAG_ORIGIN",
                )
            targets = CHANNEL_TARGETS[parts[0]]
        for label in targets:
            result[label].append(flag)
    return {k: sorted(set(v)) for k, v in result.items()}


def screened_status(status, reasons):
    need(
        status in ("MISSING", "UNRESOLVED", "TRIAL_ONLY"),
        "UNKNOWN_STATUS",
    )
    if status == "TRIAL_ONLY" and reasons:
        return "UNRESOLVED"
    return status


def display_flag(flag):
    return "supplemental/" + flag + "/" + DISPLAY[flag.split("/")[-1]]


def compact(value):
    """Avoid additional deletion vectors in the delivery-facing object."""
    if isinstance(value, dict):
        return {
            k: compact(v) for k, v in value.items()
            if k not in ("delete", "full_and_delete")
        }
    if isinstance(value, list):
        return [compact(v) for v in value]
    return value


def diagnostics(s, proof, mapped, constant_signed):
    analysis = s["analysis"]
    tables = {}
    for key, t in analysis["tables"].items():
        tables[key] = {
            k: t[k] for k in (
                "channel", "depth", "sampled", "order", "available", "flags"
            )
        }
        tables[key].update(
            full_rank=t["ranks"][0],
            minimum_rank=min(t["ranks"]),
            full_metric=t["metric"][0],
            invalid_full=t["invalid_diagonal"][0],
            missing_groups=[
                g for g, rank in enumerate(t["ranks"][1:])
                if rank != t["depth"]
            ],
            invalid_groups=[
                g for g, bad in enumerate(t["invalid_diagonal"][1:])
                if bad
            ],
        )

    roots = compact(analysis["roots"])
    for key, original in analysis["roots"].items():
        for index, root in enumerate(original):
            deleted = root["residual2"]["delete"]
            minimum = min(deleted)
            roots[key][index].update(
                minimum_deleted_residual2=minimum,
                minimum_deleted_residual2_group=deleted.index(minimum),
                norm_available=root["residual"] is not None,
            )

    return {
        "groups": G,
        "draws_per_stratum": D,
        "unit": analysis["unit"],
        "partition": {p: s[p] for p in ("f", "j")},
        "moments": compact(analysis["moments"]),
        "tables": tables,
        "roots": roots,
        "sampled_portion": proof["sampled_portion"],
        "supplemental_flags": proof["supplemental_flags"],
        "flags_by_estimate": mapped,
        "constant_sign_deletions": proof["constant_sign_deletions"],
        "constant_signed_deletions": constant_signed,
        "rounding": proof["rounding"],
        "checks": proof["checks"],
        "replayed": proof["replayed"],
        "core_replayed": proof["core_replayed"],
    }


def make_report(original, summaries, proofs, constants):
    result = copy.deepcopy(original)
    result["original_comparison"] = compact(original)
    result["diagnostics"] = {}
    result["supplemental_rules"] = {
        "schema": "so3-direct-supplement/1",
        "channel_dependencies": CHANNEL_TARGETS,
        "estimate_dependencies": POINT_TARGETS,
        "display_categories": DISPLAY,
        "constant_sign_is_diagnostic_only": True,
        "demotion": "TRIAL_ONLY_to_UNRESOLVED_only",
        "thresholds": {
            k: verify.CFG[k] for k in (
                "min_group_fraction", "max_group_share", "max_draw_share"
            )
        },
    }

    mapped = {}
    for job in JOBS:
        mapped[job] = dependencies(proofs[job])
        result["diagnostics"][job] = diagnostics(
            summaries[job], proofs[job], mapped[job], constants[job]
        )

    for label in LABELS:
        pair = result["estimates"][label]
        original_pair = original["estimates"][label]
        additions = []
        paired_flags = set(pair["flags"])
        source, index, base = SPECS[label]
        required = [[source, index]]
        if base is not None:
            required.append([base, 0])
        pair["required_roots"] = required

        for job in JOBS:
            point = pair[job]
            extra = mapped[job][label]
            point["original_status"] = point["status"]
            point["supplemental_flags"] = list(extra)
            point["status"] = screened_status(point["status"], extra)
            point["flags"] = sorted(
                set(point["flags"]) | {display_flag(f) for f in extra}
            )
            additions.extend(job + "/" + f for f in extra)
            paired_flags.update(job + "/" + display_flag(f) for f in extra)
            if point["status"] == "UNRESOLVED":
                paired_flags.add(job + "/UNRESOLVED")

        pair["original_status"] = original_pair["status"]
        pair["supplemental_flags"] = sorted(set(additions))
        pair["flags"] = sorted(paired_flags)
        pair["status"] = screened_status(original_pair["status"], additions)
        pair["evidence"] = {
            "comparison_performed": original_pair["replication_checked"],
            "nonconstant_independent_spread":
                original_pair["stochastic_replication"],
            "within_replica_limit": (
                abs(original_pair["difference"]) <= original_pair["limit"]
                if original_pair["replication_checked"] else None
            ),
            "supplemental_pass": not additions,
            "screened_stochastic_replication": (
                original_pair["stochastic_replication"]
                and pair["status"] == "TRIAL_ONLY"
            ),
            "certifies_physical_spectrum": False,
        }

        if pair["status"] == "TRIAL_ONLY":
            need(
                not pair["flags"]
                and all(pair[j]["status"] == "TRIAL_ONLY" for j in JOBS),
                "UNPROPAGATED_FAILURE",
            )
        if any(pair[j]["status"] == "MISSING" for j in JOBS):
            need(pair["status"] == "MISSING", "MISSING_PROMOTION")

    return result


def run(label, inputs, out):
    out = Path(out)
    need(label == "directjoin", "JOIN_LABEL")
    need(
        out.is_dir() and not out.is_symlink() and not any(out.iterdir()),
        "OUTPUT_DIRECTORY",
    )
    phase = "INITIALIZATION"
    audit = {
        "schema": "so3-direct-join-audit/1",
        "verified": False,
        "streams": {},
        "certifies_physical_spectrum": False,
        "scheduler_binding": "dispatcher_receipts",
    }

    try:
        verify._numpy()
        phase = "INVENTORY"
        paths = inventory(inputs, out)
        digest = hashes(paths)
        sources = snapshot()
        audit["input_sha256"] = digest
        audit["source_sha256"] = sources

        summaries = {}
        proofs = {}
        supports = {}
        constants = {}

        phase = "PROOF_BINDING"
        for job in JOBS:
            s = verify._read_json(paths[job]["summary.json"])
            a = verify._read_json(paths["proof_" + job]["audit.json"])
            proof_metadata(job, s, a, digest, sources)
            summaries[job] = s
            proofs[job] = a
            supports[job] = support_from_proof(a)
            audit["streams"][job] = {
                "raw": digest[job]["raw.npz"],
                "summary": digest[job]["summary.json"],
                "proof": digest["proof_" + job]["audit.json"],
                "groups": G,
                "seed": SEEDS[job],
                "audit_record": a,
                "source_summary": s,
            }

        check_separation(summaries, proofs, digest)
        need(
            supports["dmain"] == supports["drep"],
            "CROSS_STREAM_LEFT_SUPPORT",
        )

        phase = "RAW_AND_SCREENS"
        for job in JOBS:
            s, a = summaries[job], proofs[job]
            raw = verify._load_raw(paths[job]["raw.npz"], s["raw"])
            array_hashes = {
                k: byte_hash(memoryview(v).cast("B"))
                for k, v in raw.items()
            }
            same(array_hashes, a["array_sha256"], "ARRAY_DIGEST")
            constants[job] = check_moments(raw, s, a, supports[job])
            check_roots(s["analysis"])
            del raw

        phase = "ORIGINAL_COMPARISON"
        original = direct.aggregate(copy.deepcopy(summaries))
        original = json.loads(wire(original))
        need(
            verify.check_combined(summaries, original) is True,
            "COMBINED_CHECK",
        )
        audit["original_comparison"] = original
        audit["original_comparison_sha256"] = byte_hash(wire(original))

        phase = "SUPPLEMENTAL_PROPAGATION"
        result = make_report(original, summaries, proofs, constants)
        need(
            result["pooled"] is False
            and set(result["estimates"]) == set(LABELS),
            "REPORT_COVERAGE",
        )
        same(result["primary"], PRIMARY, "REPORT_PRIMARY")
        same(
            byte_hash(wire(original)),
            audit["original_comparison_sha256"],
            "ORIGINAL_COMPARISON_DRIFT",
        )

        phase = "FINAL_INTEGRITY"
        same(hashes(inventory(inputs, out)), digest, "INPUT_DRIFT")
        same(snapshot(), sources, "SOURCE_DRIFT")
        audit["checks"] = {
            "proof_binding": True,
            "complete_seed_coverage": True,
            "distinct_seed_tuples": True,
            "raw_archives_and_arrays": True,
            "moments_and_screens": True,
            "rank_and_residual_presentation": True,
            "original_comparison": True,
            "supplemental_propagation": True,
            "final_integrity": True,
        }

        phase = "OUTPUT"
        audit["sha256"] = save(out / "direct.json", result)
        audit["verified"] = True
        audit["phase"] = "COMPLETE"
        save(out / "audit.json", audit)
        return True

    except BaseException as exc:
        audit["verified"] = False
        audit["phase"] = phase
        audit["error"] = (
            exc.args[0] if isinstance(exc, JoinFailure) and exc.args
            else "JOIN_VALIDATION_OR_IO_FAILURE"
        )
        try:
            if not (out / "audit.json").exists():
                save(out / "audit.json", audit)
        except BaseException:
            pass
        raise JoinFailure("DIRECT_JOIN_FAILED") from None
