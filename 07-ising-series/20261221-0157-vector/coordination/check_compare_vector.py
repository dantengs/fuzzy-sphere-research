"""CLEAN. Independent synthetic comparator preflight. Source only, unexecuted."""

import copy
import hashlib
import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import warnings
from contextlib import contextmanager
from pathlib import Path


STAGES = ("pilot", "warm", "middle", "long", "fine")
SETTINGS = {
    "pilot": (0.5, 0.025, 64, "0.5"),
    "warm": (0.5, 0.025, 128, "0.5"),
    "middle": (1.0, 0.025, 128, "1"),
    "long": (2.0, 0.025, 128, "2"),
    "fine": (2.0, 0.0125, 128, "2"),
}

HASHES = {
    "compare_vector": "0749d304d243e9587b5dd41d05cc3bd1885addab1e689313b2169b818f08a743",
    "vector_inference": "4dcac6ec1532c2aca6f28507d77aa71b57c10dba608544af4f318bee4995ab32",
    "vector_io": "3a5db2ddeebea9c7c2f76dacf22d9687004342d4055e732239dda2182969653b",
    "compare_boundary": "3559fc72fb4f7c515ef0eed342420117f8f831162d1f40f8804a66d0873be02f",
    "compare_onegap": "101fab7bccb4049e18e8022d9f38e4efa0e6f44dd976c7f600b7d1225d0f15fc",
}

MC = "b4512513e3816ed1af1f253fc01e4a49e5cc3602"
ED = "d138b4d0245e42770053b0930b866b59e44241ef"
SMC = "a8d64d40633395c92c1ddf7126e63dffc735c584"
SED = "4b38d211788554bb598158ecfc089fcd439865bc"
CONTRACT = "E6DBCDB4DF1CF654E14CCC5CA366E7A9E2942D1682D4D0E8ED5737FFB4927D86"
PARENT = "A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A"
SCHEMA = "69dd3412334f88d7a339d9a62740a4bae8b10475fc3e164e4698cfc05aeb537b"
SSCHEMA = "8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6"

GLOBAL_FLAGS = (
    "source_reviews_passed", "comparator_review_passed",
    "inputs_locked", "epyc9755_confirmed",
)
STAGE_FLAGS = (
    "authorized", "mc_locked", "ed_locked", "scalar_locked",
    "inputs_verified", "stage_metadata_verified", "trial_metadata_verified",
    "mc_clean_exit", "ed_clean_exit", "no_warnings",
)

STOP = "STOP_AND_DIAGNOSE"
NEXT = "ELIGIBLE_FOR_NEXT_STAGE_APPROVAL"
FINAL = "FINAL_REPORT_ONLY"
FUTURE = "NOT_YET_AUTHORIZED"
BLOCKED = "BLOCKED_PREREQUISITE"
RESOLVED = "RESOLVED_POSITIVE_MC_GAP"
PHASE = "preflight"


def check(condition, field):
    if not condition:
        raise AssertionError(field)


def near(actual, expected, field):
    check(math.isclose(actual, expected, rel_tol=2e-12, abs_tol=2e-14),
          field)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encoded(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True)


def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(encoded(obj) + "\n", encoding="utf-8")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def same(left, right):
    return encoded(left) == encoded(right)


@contextmanager
def changed(path, data):
    original = path.read_bytes()
    try:
        if data is None:
            path.unlink()
        elif isinstance(data, str):
            path.write_text(data, encoding="utf-8")
        else:
            write(path, data)
        yield
    finally:
        path.write_bytes(original)


def load(name, path, data):
    check(name not in sys.modules, name + ".preloaded")
    spec = importlib.util.spec_from_file_location(name, path)
    check(spec is not None, name + ".spec")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    exec(compile(data, str(path), "exec"), module.__dict__)
    return module


def sources(candidate, tmp):
    check(candidate.is_absolute() and candidate.name == "compare_vector.py",
          "compare_vector.path")
    check(candidate.resolve() == candidate, "compare_vector.redirect")
    verified = {}
    for name, expected in HASHES.items():
        path = candidate.with_name(name + ".py")
        check(path.resolve() == path and path.is_file(), name + ".path")
        data = path.read_bytes()
        check(digest(data) == expected, name + ".sha256")
        verified[name] = (path, data)

    sys.pycache_prefix = str(tmp / "unused-cache")
    import numpy as np
    import scipy

    check(np.__version__ == "2.0.2", "runtime.numpy")
    check(scipy.__version__ == "1.13.1", "runtime.scipy")
    np.seterr(all="raise")
    warnings.simplefilter("error")

    for name in ("compare_onegap", "compare_boundary", "vector_inference",
                 "vector_io", "compare_vector"):
        load(name, *verified[name])

    sibling = Path(__file__).resolve().with_name("check_vector_inference.py")
    check(sibling.is_file() and sibling.resolve() == sibling,
          "check_vector_inference.path")
    suite = load("check_vector_inference", sibling, sibling.read_bytes())
    check(suite.evaluate is sys.modules["vector_inference"].evaluate,
          "check_vector_inference.binding")
    try:
        suite.run()
    except Exception:
        raise AssertionError("check_vector_inference.run") from None

    io = sys.modules["vector_io"]
    comparator = sys.modules["compare_vector"]
    check(io.C is sys.modules["compare_boundary"], "vector_io.boundary")
    check(io.B.SETTINGS == SETTINGS and io.STAGES == STAGES,
          "vector_io.settings")
    check(comparator.HASHES == {
        k: v for k, v in HASHES.items() if k != "compare_vector"
    }, "compare_vector.module_sha256")
    return io, comparator, verified


def attestation(through="fine", scalar=False):
    limit = -1 if through == "precheck" else STAGES.index(through)
    doc = dict(
        schema="onegap-precheck-v1" if scalar else "vector-precheck-v1",
        mc_pin=SMC if scalar else MC,
        ed_pin=SED if scalar else ED,
        contract=PARENT if scalar else CONTRACT,
        ed_schema_sha256=SSCHEMA if scalar else SCHEMA,
        comparator_sha256=HASHES[
            "compare_boundary" if scalar else "compare_vector"],
        mc_check=dict(clean_exit=True, all_tests_run=True, no_skips=True,
                      no_warnings=True, passed=True),
        ed_check=dict(clean_exit=True, no_warnings=True, assembly_passed=True,
                      trials_passed=True, passed=True),
        stages={},
        provenance="synthetic-only",
    )
    doc.update(dict.fromkeys(GLOBAL_FLAGS, True))
    if not scalar:
        doc.update(scalar_mc_pin=SMC, scalar_ed_pin=SED)

    for i, stage in enumerate(STAGES[:limit + 1]):
        beta, dt, discard, key = SETTINGS[stage]
        stream = (301 if scalar else 401) + i
        a = dict(stage=stage, stream=stream, beta=beta, dt=dt,
                 discard=discard, keep=512, ed_beta=key,
                 mc_pin=doc["mc_pin"], ed_pin=doc["ed_pin"])
        a.update(dict.fromkeys(STAGE_FLAGS, True))
        if scalar:
            del a["scalar_locked"]
        else:
            a["seed"] = [20261221, stream, 2]
        doc["stages"][stage] = a
    return doc


def reference(key, scalar=False, energy=5.0):
    theta = float(key) / 2
    meta = (
        f"meta,{SED if scalar else ED},{PARENT if scalar else CONTRACT},"
        f"1.11.7,2.0.1,{key},5,5,3.160,9.5,2.0,absolute_total,"
    )
    if scalar:
        rows = [
            meta + "D,sum_Di_over_sqrt5,half_beta",
            "assembly,4,0,0,0",
            "global,1,252,1,0,2,0,0,0,1,1,1,supported",
            "odd,3,4,1,0,2,0,0,0,1,1,1,supported",
            "gap,2,0",
            f"finite,{key},{theta},0.5,1,0,0.5,3,0,2,0,0,0",
            "complete",
        ]
    else:
        rows = [
            meta + f"sum_mi_Di_over_sqrt10,half_beta,1,0,-1,{SED},{PARENT}",
            "assembly,252,3,3,0,0,0,0,0,0",
            "trial,0,0",
            "restriction,0,0,1e-13,10,1e-12,2e-12",
            f"vector,{energy},3,1,0,2,0,0,1e-10,1,0.99,1,supported,3",
            f"finite,{key},{theta},0.5,{energy},0,1e-10,1e-10,0",
            "complete",
        ]
    return "\n".join(rows) + "\n"


def put_reference(root, key, scalar=False, energy=5.0):
    path = root / "ed" / key / "reference.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(reference(key, scalar, energy), encoding="utf-8")


def draws(discard, layers, energy, labels, constant=False):
    # Identical half distributions and alternating 32-draw imbalances.
    for i in range(-discard, 512):
        order = i % 5
        counts = [order] + [0] * (layers - 1)
        cutoff = 9 if (i // 32) % 2 == 0 else 7
        sign = 1 if i % 16 < cutoff else -1
        numerator = 0.5 * (energy + (0 if constant else sign))
        yield [i, counts, order, 0, i % labels, 0.5, numerator]


def make_mc(root, stage, scalar=False, energy=5.0):
    import numpy as np

    beta, dt, discard, _ = SETTINGS[stage]
    stream = (301 if scalar else 401) + STAGES.index(stage)
    layers = int(beta / dt)
    directory = root / "mc" / stage
    directory.mkdir(parents=True, exist_ok=True)
    doc = dict(
        method="boundary-v1" if scalar else "vector-v1",
        stage=stage, stream=stream, N=5, Ne=5, h=3.160, V0=9.5, V1=2.0,
        beta=beta, dt=dt, discard=discard, keep=512, rng="PCG64",
        numpy="2.0.2", python="3.9.25 synthetic",
        raw_moments="reduced", summary_Z_K="absolute",
        columns=["index", "orders", "left", "right", "label", "D", "K"],
    )
    trials = (("even", 0, 1.0), ("odd", 1, 3.0)) if scalar else (
        ("vector", 2, energy),)
    if scalar:
        doc["gap"] = 2.0

    for name, trial, center in trials:
        info = dict(
            seed=[20261221, stream, trial],
            parity=1 if trial == 0 else -1, layers=layers,
            shift=1.0, rate=1.0, block_power=1,
            absolute_prefactor=1.0, D_reduced=0.5,
            K_reduced=0.5 * center, Z=0.5, K=0.5 * center, E=center,
        )
        if scalar:
            t = np.sqrt([1.0, 5.0, 10.0, 0.0]) / 4
            if trial:
                t *= np.array([5, 3, 1, 0]) / math.sqrt(5)
            info.update(H=np.diag([0.0, 1.0, 1.0, 1.0]).tolist(),
                        trial=t.tolist())
        else:
            info.update(
                L=1, M=0, trial=[0.5, math.sqrt(3) / 2, 0.0],
                H=[[1.0, -0.25, 0.0],
                   [-0.25, 1.0, -0.25],
                   [0.0, -0.25, 1.0]],
            )
        doc[name] = info
        path = directory / (name + ".jsonl")
        path.write_text("".join(
            encoded(row) + "\n"
            for row in draws(discard, layers, center, 3 if scalar else 2)
        ), encoding="utf-8")
    write(directory / "summary.json", doc)


def invoke(script, through, root, pre, out, cwd):
    command = [
        sys.executable, "-B", "-E", "-s",
        "-X", "pycache_prefix=" + str(cwd / "unused-cache"),
        str(script), "--through", through, "--inputs", str(root),
        "--precheck", str(pre), "--out", str(out),
    ]
    result = subprocess.run(
        command, cwd=str(cwd), stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        check=False, timeout=120,
    )
    check(result.stdout == b"", script.stem + ".stdout")
    check(result.stderr == b"", script.stem + ".stderr")
    return result.returncode


def expected_status(through, failure=None, assessment=False):
    limit = -1 if through == "precheck" else STAGES.index(through)
    stop = (-1 if failure == "precheck" else
            STAGES.index(failure) if failure is not None else len(STAGES))
    states = {}
    for i, stage in enumerate(STAGES):
        states[stage] = (
            FUTURE if i > limit else
            BLOCKED if i > stop else
            "FAIL" if i == stop else "PASS"
        )
    success = failure is None
    final = through == "fine"
    return dict(
        through=through, precheck_passed=failure != "precheck",
        stages=states,
        next_permission=STAGES[limit + 1] if success and not final else None,
        decision=(FINAL if final else NEXT) if success else STOP,
        final_assessment_available=(success and final) or assessment,
        automatic_escalation=False,
    )


def build_scalar(candidate, tmp, root):
    global PHASE
    scalar = tmp / "scalar-fixtures"
    (root / "scalar").mkdir(parents=True)
    for key in ("0.5", "1", "2"):
        put_reference(scalar, key, scalar=True)
        target = root / "scalar-ed" / key / "reference.csv"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((scalar / "ed" / key / "reference.csv").read_bytes())

    for stage in STAGES:
        PHASE = "scalar." + stage
        make_mc(scalar, stage, scalar=True)
        pre = tmp / ("scalar-" + stage + ".json")
        write(pre, attestation(stage, scalar=True))
        out = root / "scalar" / stage
        rc = invoke(candidate.with_name("compare_boundary.py"),
                    stage, scalar, pre, out, tmp)
        check(rc == 0, PHASE + ".exit")
        check(same(read(out / "status.json"), expected_status(stage)),
              PHASE + ".status")
        table = read(out / "comparison.json")
        check(table["comparator_sha256"] == HASHES["compare_boundary"] and
              table["base_sha256"] == HASHES["compare_onegap"],
              PHASE + ".digest")
        check(table["stages"][stage]["passed"] is True, PHASE + ".passed")


class Harness:
    def __init__(self, candidate, tmp, root):
        self.candidate = candidate
        self.tmp = tmp
        self.root = root
        self.count = 0

    def run(self, label, through, failure=None, doc=None,
            script=None, inputs=None, assessment=False):
        global PHASE
        PHASE = label
        self.count += 1
        folder = self.tmp / ("case-" + str(self.count))
        folder.mkdir()
        pre = folder / "attestation.json"
        out = folder / "sealed"
        if doc is None:
            doc = attestation(through)
        if isinstance(doc, str):
            pre.write_text(doc, encoding="utf-8")
        else:
            write(pre, doc)

        rc = invoke(script or self.candidate, through,
                    self.root if inputs is None else inputs, pre, out, self.tmp)
        check(rc == (0 if failure is None else 1), label + ".exit")
        status = read(out / "status.json")
        table = read(out / "comparison.json")
        expected = expected_status(through, failure, assessment)
        check(same(status, expected), label + ".status")
        check(table["through"] == through, label + ".through")
        check(table["comparator_sha256"] == HASHES["compare_vector"],
              label + ".comparator_sha256")
        check(table["precheck_sha256"] == digest(pre.read_bytes()),
              label + ".precheck_sha256")
        check(bool(table["precheck_errors"]) == (failure == "precheck"),
              label + ".precheck_errors")
        if not isinstance(doc, str):
            check(same(table["attestation"], doc), label + ".attestation")
        if failure != "precheck":
            check(table["module_sha256"] == {
                k: v for k, v in HASHES.items() if k != "compare_vector"
            }, label + ".module_sha256")
            check(table["runtime"] == dict(
                python="3.9.25", numpy="2.0.2", scipy="1.13.1"),
                label + ".runtime")

        check(set(table["stages"]) == set(STAGES), label + ".stages")
        for stage, state in expected["stages"].items():
            record = table["stages"][stage]
            prefix = label + "." + stage
            check(record["stage"] == stage and record["state"] == state,
                  prefix + ".state")
            if state in (BLOCKED, FUTURE):
                check(same(record, dict(stage=stage, state=state,
                                        passed=None, errors=[])),
                      prefix + ".untouched")
            elif state == "FAIL":
                check(record["passed"] is False and record["errors"],
                      prefix + ".failure_evidence")
            else:
                check(record["passed"] is True and record["errors"] == [],
                      prefix + ".passed")
                check(record["eligible"] is True and
                      record["prefix_passed"] is True,
                      prefix + ".eligibility")
                check(set(record["rows"]) == set("GSVABR") and
                      all(r["passed"] is True for r in record["rows"].values()),
                      prefix + ".rows")
                check(("final" in record) == (stage == "fine"),
                      prefix + ".final_scope")

        check((table["final"] is not None) ==
              expected["final_assessment_available"], label + ".final")
        if table["final"] is not None:
            check(same(table["final"], table["stages"]["fine"]["final"]),
                  label + ".final_copy")
        if through == "precheck" or failure == "precheck":
            check(table["references"] == {}, label + ".references")
        return table, pre, out


def operational_checks(h, comparator, verified):
    table, pre, out = h.run("precheck", "precheck",
                            inputs=h.tmp / "absent-scientific-input")
    check(table["references"] == {}, "precheck.scientific_inputs")
    before = [(out / name).read_bytes()
              for name in ("comparison.json", "status.json")]
    check(invoke(h.candidate, "precheck", h.root, pre, out, h.tmp) == 1,
          "output.exclusive")
    check(before == [(out / name).read_bytes()
                     for name in ("comparison.json", "status.json")],
          "output.preservation")
    check(invoke(h.candidate, "precheck", h.root, pre,
                 Path("relative-output"), h.tmp) == 1,
          "output.absolute")
    check(not (h.tmp / "relative-output").exists(), "output.relative")

    doc = attestation("pilot")
    for section, fields in (
        (None, GLOBAL_FLAGS),
        ("mc_check", tuple(doc["mc_check"])),
        ("ed_check", tuple(doc["ed_check"])),
    ):
        for field in fields:
            for value in (False, 1, None):
                bad = copy.deepcopy(doc)
                target = bad if section is None else bad[section]
                if value is None:
                    del target[field]
                else:
                    target[field] = value
                errors = comparator.precheck(bad, HASHES["compare_vector"])
                check(any(field in e for e in errors),
                      "precheck." + field)

    for key in ("schema", "mc_pin", "ed_pin", "scalar_mc_pin",
                "scalar_ed_pin", "contract", "ed_schema_sha256",
                "comparator_sha256"):
        bad = copy.deepcopy(doc)
        bad[key] = "invalid"
        check(any(key in e for e in comparator.precheck(
            bad, HASHES["compare_vector"])), "precheck." + key)

    for field in STAGE_FLAGS:
        for value in (False, 1, None):
            bad = copy.deepcopy(doc)
            stage = bad["stages"]["pilot"]
            if value is None:
                del stage[field]
            else:
                stage[field] = value
            errors = comparator.authorize("pilot", bad, SETTINGS)
            check(any(field in e for e in errors), "authorization." + field)

    for field, value in (
        ("stage", "warm"), ("stream", 401.0), ("beta", True),
        ("dt", "0.025"), ("discard", 128), ("keep", 512.0),
        ("ed_beta", 0.5), ("mc_pin", SMC), ("ed_pin", SED),
        ("seed", [20261221, 401, 2.0]),
    ):
        bad = copy.deepcopy(doc)
        bad["stages"]["pilot"][field] = value
        errors = comparator.authorize("pilot", bad, SETTINGS)
        check(any(field in e for e in errors), "authorization." + field)

    bad = copy.deepcopy(doc)
    bad["mc_check"]["no_skips"] = 1
    h.run("precheck.no_skips", "pilot", "precheck", bad)
    bad = copy.deepcopy(doc)
    bad["comparator_sha256"] = "0" * 64
    h.run("precheck.digest", "pilot", "precheck", bad)
    for label, data in (
        ("duplicate", '{"schema":"duplicate",' + encoded(doc)[1:]),
        ("constant", '{"extra":NaN,' + encoded(doc)[1:]),
        ("overflow", '{"extra":1e999,' + encoded(doc)[1:]),
        ("truncated", encoded(doc)[:-1]),
    ):
        table, _, _ = h.run("precheck." + label, "pilot", "precheck", data)
        check("traceback" in table["precheck_exception"],
              "precheck." + label + ".exception")

    altered = h.tmp / "altered-source"
    altered.mkdir()
    for name, (_, data) in verified.items():
        if name == "vector_io":
            data += b"\nraise RuntimeError('unexpected import')\n"
        (altered / (name + ".py")).write_bytes(data)
    table, _, _ = h.run(
        "dependency.digest", "precheck", "precheck",
        script=altered / "compare_vector.py")
    check(table["precheck_errors"] == ["vector_io SHA-256 mismatch"],
          "dependency.digest.reason")
    check(table["module_sha256"]["vector_io"] != HASHES["vector_io"] and
          "runtime" not in table, "dependency.digest.order")

    table, _, _ = h.run("missing.inputs", "warm", "pilot")
    record = table["stages"]["pilot"]
    check(record["failure_phase"] == "load_stage" and
          bool(record["exception"]["traceback"]), "missing.inputs.exception")


def reject_io(io, stage, root, refs, field, reason=None):
    previous = encoded(refs)
    try:
        io.load_stage(stage, root, refs)
    except ValueError as exc:
        if reason is not None:
            check(reason in str(exc), field + ".reason")
    else:
        raise AssertionError(field + ".accepted")
    check(encoded(refs) == previous, field + ".cache")


def edit_csv(text, row, column, value):
    lines = text.splitlines()
    cells = lines[row].split(",")
    cells[column] = value
    lines[row] = ",".join(cells)
    return "\n".join(lines) + "\n"


def io_checks(io, root):
    global PHASE
    PHASE = "vector_io"
    reject_io(io, "warm", root, {}, "prefix.skipped")
    refs = {}
    report = io.load_stage("pilot", root, refs)
    check(report["eligible"] is True and report["errors"] == [],
          "pilot.io.eligible")
    check(set(report["inputs"]) == set("GSAV"), "pilot.io.inputs")
    check(report["trial"]["labels"]["label_order"] == [0, 1],
          "pilot.io.labels")
    check(report["trial"]["labels"]["retained_counts"] == [256, 256],
          "pilot.io.counts")
    check(report["trial"]["labels"]["discarded_counts"] == [32, 32],
          "pilot.io.discard")
    check(report["normalization"]["descriptive_only"] is True,
          "pilot.io.normalization")
    near(report["inputs"]["V"]["mc"]["se"], 0.125 / math.sqrt(15),
         "pilot.io.main_se")
    reject_io(io, "pilot", root, refs, "prefix.repeated")
    reject_io(io, "middle", root, refs, "prefix.missing_warm")

    path = root / "ed" / "0.5" / "reference.csv"
    original = path.read_text(encoding="utf-8")
    with changed(path, edit_csv(original, 5, 3, "0.75")):
        reject_io(io, "warm", root, refs, "ed.equal_beta",
                  "changed equal-beta vector reference")

    for field, row, column, value in (
        ("source", 0, 1, SED),
        ("contract", 0, 2, PARENT),
        ("version", 0, 4, "2.0.0"),
        ("stage", 0, 5, "1"),
        ("coupling", 0, 8, "3.16"),
        ("trial_name", 0, 12, "D"),
        ("parity", 0, 16, "1"),
        ("base", 0, 17, ED),
        ("parent", 0, 18, CONTRACT),
        ("basis", 1, 1, "251"),
        ("dimension", 1, 3, "4"),
        ("hermiticity", 1, 5, "1e-10"),
        ("phase", 2, 1, "1e-10"),
        ("restriction", 3, 2, "1e-10"),
        ("allowance", 3, 6, "0"),
        ("multiplicity", 4, 3, "1.0"),
        ("separation", 4, 5, "Inf"),
        ("support", 4, 10, "0"),
        ("rotation", 4, 13, "1"),
        ("theta", 5, 2, "0.5"),
        ("normalization", 5, 3, "0"),
        ("energy", 5, 4, "4"),
        ("uncertainty", 5, 6, "-1"),
        ("underflow", 5, 7, "1e-999"),
        ("nonfinite", 5, 8, "NaN"),
        ("terminal", 6, 0, "failure"),
    ):
        with changed(path, edit_csv(original, row, column, value)):
            reject_io(io, "pilot", root, {}, "ed." + field)

    for label, data in (
        ("missing", None),
        ("truncated", original.rsplit("complete", 1)[0]),
        ("duplicate", original + "complete\n"),
        ("failure", original + "failure,trial,rejected\n"),
        ("quoted", original.replace("trial,0,0", 'trial,"0",0')),
    ):
        with changed(path, data):
            reject_io(io, "pilot", root, {}, "ed." + label)

    for state, replacements in (
        ("absent_or_unresolved", ((10, "0"),)),
        ("unresolved", ((5, "3e-10"), (10, "0"))),
        ("cluster_only", ((3, "2"), (13, "6"))),
    ):
        data = edit_csv(original, 4, 12, state)
        for column, value in replacements:
            data = edit_csv(data, 4, column, value)
        with changed(path, data):
            report = io.load_stage("pilot", root, {})
            check(report["eligible"] is False and
                  report["vector_reference"]["support"]["state"] == state and
                  "vector ED support: " + state in report["errors"],
                  "ed.state." + state)

    summary = root / "mc" / "pilot" / "summary.json"
    for field, value in (
        ("method", "boundary-v1"), ("stream", 301), ("keep", 511),
        ("python", "3.9.24"), ("numpy", "2.0.1"), ("extra", True),
        ("vector.seed", [20261221, 401, 1]),
        ("vector.L", True), ("vector.M", 1), ("vector.layers", 21),
        ("vector.trial", [0.5, 0.5, 0.0]), ("vector.block_power", 3),
        ("vector.rate", 0.0), ("vector.absolute_prefactor", 2.0),
    ):
        obj = read(summary)
        target = obj["vector"] if "." in field else obj
        target[field.split(".")[-1]] = value
        with changed(summary, obj):
            reject_io(io, "pilot", root, {}, "summary." + field)

    raw = summary.with_name("vector.jsonl")
    lines = raw.read_text(encoding="utf-8").splitlines()
    for label, index, column, value in (
        ("discard_label", 0, 4, 2),
        ("retained_label", 64, 4, 2),
        ("boolean_label", 64, 4, True),
        ("index", 64, 0, 1),
        ("orders", 64, 1, [0]),
        ("half", 64, 2, 1),
        ("denominator", 64, 5, 0.0),
        ("numerator", 64, 6, None),
    ):
        modified = lines.copy()
        row = json.loads(modified[index])
        row[column] = value
        modified[index] = encoded(row)
        with changed(raw, "\n".join(modified) + "\n"):
            reject_io(io, "pilot", root, {}, "raw." + label)

    with changed(raw, "\n".join(lines[:-1]) + "\n"):
        reject_io(io, "pilot", root, {}, "raw.truncated")

    scalar = root / "scalar" / "warm" / "comparison.json"
    obj = read(scalar)
    obj["stages"]["pilot"]["summary"]["gap"] += 1
    with changed(scalar, obj):
        reject_io(io, "warm", root, refs, "scalar.changed_prefix",
                  "changed locked scalar prefix")

    scalar_ed = root / "scalar-ed" / "0.5" / "reference.csv"
    data = scalar_ed.read_text(encoding="utf-8")
    with changed(scalar_ed, edit_csv(data, 5, 3, "0.75")):
        reject_io(io, "pilot", root, {}, "scalar.reference",
                  "scalar comparison references differ")

    io.load_stage("warm", root, refs)
    middle = root / "ed" / "1" / "reference.csv"
    data = middle.read_text(encoding="utf-8")
    with changed(middle, edit_csv(data, 4, 1, "4.5")):
        reject_io(io, "middle", root, refs, "ed.changed_asymptotic",
                  "inconsistent repeated vector ED")
    for stage in ("middle", "long"):
        io.load_stage(stage, root, refs)

    fine = root / "scalar" / "fine" / "comparison.json"
    obj = read(fine)
    obj["final"]["projected_status"] = "UNRESOLVED_NONZERO_GAP"
    with changed(fine, obj):
        reject_io(io, "fine", root, refs, "scalar.final",
                  "locked scalar final assessment inconsistent")
    report = io.load_stage("fine", root, refs)
    check(report["scalar_final"]["projected_status"] == RESOLVED,
          "scalar.final.original")


def cli_checks(h):
    root = h.root
    for stage in STAGES:
        table, _, _ = h.run("prefix." + stage, stage)
        keys = {SETTINGS[s][3] for s in STAGES[:STAGES.index(stage) + 1]}
        refs = table["references"]
        check(set(refs["scalar"]) == set(refs["vector"]) == keys,
              "prefix." + stage + ".references")
        check(set(refs["scalar_stages"]) ==
              set(STAGES[:STAGES.index(stage) + 1]),
              "prefix." + stage + ".scalar_stages")

    fine = table["stages"]["fine"]
    final = table["final"]
    locked = read(root / "scalar" / "fine" / "comparison.json")["final"]
    check(same(final["scalar_final"], locked), "fine.scalar_final")
    check(final["scalar_verdict_external"] is True and
          final["stage_passed"] is True, "fine.qualification")
    for key in ("finite_setting_status", "ed_status", "projected_status"):
        check(final["gaps"]["A"][key] == locked[key],
              "fine.scalar." + key)
    check(final["gaps"]["A"]["projected_status"] == RESOLVED and
          final["gaps"]["B"]["projected_status"] == RESOLVED,
          "fine.gaps")
    check(final["ratio"]["projected_status"] == "RESOLVED_POSITIVE_MC_RATIO",
          "fine.ratio")
    near(fine["rows"]["A"]["mc"]["value"], 2.0, "fine.A")
    near(fine["rows"]["B"]["mc"]["value"], 4.0, "fine.B")
    near(fine["rows"]["R"]["mc"]["value"], 2.0, "fine.R")
    se = 0.125 / math.sqrt(15)
    near(fine["covariance"]["A"]["B"], se ** 2, "fine.shared_ground")
    near(fine["rows"]["R"]["mc"]["se"], math.sqrt(1.5) * se,
         "fine.ratio_se")
    near(fine["stage_difference_covariance"]["A"]["B"],
         2 * se ** 2, "fine.shared_ground_difference")

    doc = attestation("middle")
    del doc["stages"]["warm"]
    table, _, _ = h.run("authorization.skipped", "middle", "warm", doc)
    record = table["stages"]["warm"]
    check(record["failure"] == "UNVERIFIED_OR_UNAUTHORIZED_INPUTS" and
          "input_report" not in record, "authorization.skipped.evidence")

    for field, value in (("authorized", False), ("scalar_locked", 1),
                         ("no_warnings", False),
                         ("seed", [20261221, 401, True])):
        doc = attestation("warm")
        doc["stages"]["pilot"][field] = value
        table, _, _ = h.run("authorization." + field, "warm", "pilot", doc)
        record = table["stages"]["pilot"]
        check(record["failure"] == "UNVERIFIED_OR_UNAUTHORIZED_INPUTS" and
              any(field in e for e in record["errors"]) and
              table["references"] == {}, "authorization." + field + ".reason")

    path = root / "scalar" / "warm" / "comparison.json"
    obj = read(path)
    obj["stages"]["pilot"]["rows"]["gap"]["mc"]["value"] += 1
    with changed(path, obj):
        table, _, _ = h.run("scalar.changed", "fine", "warm")
        record = table["stages"]["warm"]
        check(record["failure_phase"] == "load_stage" and
              "changed locked scalar prefix" in record["exception"]["message"],
              "scalar.changed.reason")
        check(set(table["references"]["scalar_stages"]) == {"pilot"},
              "scalar.changed.stop")

    path = root / "ed" / "0.5" / "reference.csv"
    original = path.read_text(encoding="utf-8")
    with changed(path, edit_csv(original, 4, 13, "1")):
        table, _, _ = h.run("ed.malformed", "warm", "pilot")
        record = table["stages"]["pilot"]
        check(record["failure"] == "COMPARISON_ERROR" and
              record["failure_phase"] == "load_stage" and
              bool(record["exception"]["traceback"]),
              "ed.malformed.evidence")

    unsupported = edit_csv(original, 4, 10, "0")
    unsupported = edit_csv(unsupported, 4, 12, "absent_or_unresolved")
    with changed(path, unsupported):
        table, _, _ = h.run("ed.unsupported", "warm", "pilot")
        record = table["stages"]["pilot"]
        check(record["eligible"] is False and
              record["input_report"]["vector_reference"]["support"]["state"]
              == "absent_or_unresolved", "ed.unsupported.evidence")

    summary = root / "mc" / "pilot" / "summary.json"
    obj = read(summary)
    obj["vector"]["K_reduced"] += 1.0
    with changed(summary, obj):
        table, _, _ = h.run("summary.changed", "warm", "pilot")
        record = table["stages"]["pilot"]
        check(record["eligible"] is False and
              "summary mismatch: K_reduced" in
              record["input_report"]["trial"]["errors"],
              "summary.changed.evidence")

    raw = summary.with_name("vector.jsonl")
    constant = "".join(encoded(row) + "\n" for row in
                       draws(64, 20, 5.0, 2, constant=True))
    with changed(raw, constant):
        table, _, _ = h.run("statistics.zero_se", "fine", "pilot")
        record = table["stages"]["pilot"]
        check(record["failure"] == "FAILED_STATISTICS" and
              record["inference_attempted"] is False and
              "ZERO_VECTOR_MAIN_ENERGY_SE" in record["errors"] and
              record["input_report"]["trial"]["checks"][
                  "main_positive_energy_se"] is False,
              "statistics.zero_se.evidence")

    # A valid input with incompatible fine statistics still has a sealed
    # assessment. It cannot obtain a successful prefix decision.
    make_mc(root, "fine", energy=6.0)
    table, _, _ = h.run("fine.incompatible", "fine", "fine", assessment=True)
    record = table["stages"]["fine"]
    check(record["eligible"] is True and
          record["rows"]["V"]["finite_comparison"]["passed"] is False and
          record["rows"]["V"]["stage_difference"]["passed"] is False and
          table["final"]["stage_passed"] is False,
          "fine.incompatible.evidence")

    # A successful operational prefix can leave the second gap unresolved.
    for key in ("0.5", "1", "2"):
        put_reference(root, key, energy=1.0625)
    for stage in STAGES:
        make_mc(root, stage, energy=1.0625)
    table, _, _ = h.run("fine.unresolved", "fine")
    final = table["final"]
    check(final["stage_passed"] is True and
          final["gaps"]["A"]["projected_status"] == RESOLVED and
          final["gaps"]["B"]["projected_status"] == "UNRESOLVED_NONZERO_GAP",
          "fine.unresolved.gaps")
    check(final["ratio"]["projected_status"] == "UNRESOLVED_RATIO" and
          bool(final["ratio"]["blockers"]), "fine.unresolved.ratio")


def main():
    global PHASE
    warnings.simplefilter("error")
    check(len(sys.argv) == 2, "argument.comparator")
    check(sys.version_info[:3] == (3, 9, 25), "runtime.python")
    check(sys.flags.dont_write_bytecode and sys.flags.ignore_environment
          and sys.flags.no_user_site, "runtime.flags")
    candidate = Path(sys.argv[1])
    with tempfile.TemporaryDirectory(prefix="synthetic-vector-") as directory:
        tmp = Path(directory).resolve()
        root = tmp / "inputs"
        PHASE = "sources"
        io, comparator, verified = sources(candidate, tmp)
        harness = Harness(candidate, tmp, root)
        PHASE = "operational"
        operational_checks(harness, comparator, verified)
        build_scalar(candidate, tmp, root)
        PHASE = "vector.fixtures"
        for key in ("0.5", "1", "2"):
            put_reference(root, key)
        for stage in STAGES:
            make_mc(root, stage)
        io_checks(io, root)
        cli_checks(harness)
    print("PASS synthetic comparator checks")


if __name__ == "__main__":
    try:
        main()
    except AssertionError:
        raise
    except Exception:
        raise AssertionError(PHASE) from None
