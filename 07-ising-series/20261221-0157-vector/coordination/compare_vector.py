"""compare_vector.py — independent sealed vector comparison.

Requires externally verified immutable sources, launch attestations,
independent verify_vector.py certification and individually locked inputs.
No solver imports, stage launches, retries or release authority.
"""

import argparse
import hashlib
import importlib.util
import json
import math
import sys
import traceback
import warnings
from pathlib import Path


HERE = Path(__file__).resolve()
STAGES = ("pilot", "warm", "middle", "long", "fine")

PINS = dict(
    schema="vector-precheck-v1",
    mc_pin="b4512513e3816ed1af1f253fc01e4a49e5cc3602",
    ed_pin="d138b4d0245e42770053b0930b866b59e44241ef",
    contract="E6DBCDB4DF1CF654E14CCC5CA366E7A9E2942D1682D4D0E8ED5737FFB4927D86",
    ed_schema_sha256="69dd3412334f88d7a339d9a62740a4bae8b10475fc3e164e4698cfc05aeb537b",
    scalar_mc_pin="a8d64d40633395c92c1ddf7126e63dffc735c584",
    scalar_ed_pin="4b38d211788554bb598158ecfc089fcd439865bc",
)

HASHES = {
    "compare_onegap": "101fab7bccb4049e18e8022d9f38e4efa0e6f44dd976c7f600b7d1225d0f15fc",
    "compare_boundary": "3559fc72fb4f7c515ef0eed342420117f8f831162d1f40f8804a66d0873be02f",
    "vector_inference": "4dcac6ec1532c2aca6f28507d77aa71b57c10dba608544af4f318bee4995ab32",
    "vector_io": "3a5db2ddeebea9c7c2f76dacf22d9687004342d4055e732239dda2182969653b",
}

GLOBAL_FLAGS = (
    "source_reviews_passed", "comparator_review_passed",
    "inputs_locked", "epyc9755_confirmed",
)
MC_FLAGS = (
    "clean_exit", "all_tests_run", "no_skips", "no_warnings", "passed",
)
ED_FLAGS = (
    "clean_exit", "no_warnings", "assembly_passed", "trials_passed", "passed",
)
STAGE_FLAGS = (
    "authorized", "mc_locked", "ed_locked", "scalar_locked",
    "inputs_verified", "stage_metadata_verified", "trial_metadata_verified",
    "mc_clean_exit", "ed_clean_exit", "no_warnings",
)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON key: " + key)
        result[key] = value
    return result


def reject_constant(value):
    raise ValueError("invalid JSON numeric constant: " + value)


def finite_float(value):
    number = float(value)
    require(math.isfinite(number), "nonfinite JSON number")
    return number


def read_attestation(path, table):
    data = path.read_bytes()
    table["precheck_sha256"] = sha256(data)
    doc = json.loads(
        data.decode("utf-8"),
        object_pairs_hook=unique_object,
        parse_constant=reject_constant,
        parse_float=finite_float,
    )
    require(isinstance(doc, dict), "invalid precheck object")
    table["attestation"] = doc
    return doc


def flag_errors(obj, fields, prefix):
    if not isinstance(obj, dict):
        return [prefix + ": missing or invalid object"]
    return [prefix + "." + key + " must be true"
            for key in fields if obj.get(key) is not True]


def metadata_errors(obj, expected, prefix):
    errors = []
    for key, value in expected.items():
        actual = obj.get(key)
        if type(value) is float:
            valid = type(actual) in (int, float) and actual == value
        elif type(value) is list:
            valid = (type(actual) is list and
                     all(type(x) is int for x in actual) and
                     actual == value)
        else:
            valid = type(actual) is type(value) and actual == value
        if not valid:
            errors.append(prefix + ": metadata mismatch: " + key)
    return errors


def precheck(doc, comparator_sha256):
    expected = dict(PINS, comparator_sha256=comparator_sha256)
    errors = metadata_errors(doc, expected, "precheck")
    errors.extend(flag_errors(doc, GLOBAL_FLAGS, "precheck"))
    errors.extend(flag_errors(doc.get("mc_check"), MC_FLAGS, "mc_check"))
    errors.extend(flag_errors(doc.get("ed_check"), ED_FLAGS, "ed_check"))
    if not isinstance(doc.get("stages"), dict):
        errors.append("missing or invalid stages object")
    return errors


def authorize(stage, doc, settings):
    att = doc["stages"].get(stage)
    errors = flag_errors(att, STAGE_FLAGS, stage)
    if not isinstance(att, dict):
        return errors

    beta, dt, discard, key = settings[stage]
    stream = 401 + STAGES.index(stage)
    expected = dict(
        stage=stage, stream=stream, beta=beta, dt=dt,
        discard=discard, keep=512, seed=[20261221, stream, 2],
        ed_beta=key, mc_pin=PINS["mc_pin"], ed_pin=PINS["ed_pin"],
    )
    errors.extend(metadata_errors(att, expected, stage))
    return errors


def verified_sources(table):
    sources = {}
    actual = table["module_sha256"]
    for name, expected in HASHES.items():
        path = HERE.with_name(name + ".py")
        require(path.resolve() == path, "redirected module: " + name)
        data = path.read_bytes()
        actual[name] = sha256(data)
        sources[name] = (path, data)

    for name, expected in HASHES.items():
        require(actual[name] == expected, name + " SHA-256 mismatch")
    return sources


def load_verified(name, sources):
    # Execute exactly the verified source bytes, bypassing bytecode caches.
    require(name not in sys.modules, "unexpected preloaded module: " + name)
    path, data = sources[name]
    spec = importlib.util.spec_from_file_location(name, path)
    require(spec is not None, "missing module specification: " + name)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        exec(compile(data, str(path), "exec"), module.__dict__)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return module


def dependencies(table, out):
    require(sys.version_info[:3] == (3, 9, 25), "Python version mismatch")
    require(sys.flags.dont_write_bytecode and sys.flags.ignore_environment
            and sys.flags.no_user_site, "required Python flags: -B -E -s")

    sources = verified_sources(table)

    # The pinned boundary helper uses its own source-file loader.
    # Direct its cache lookup to a fresh, nonexistent cache tree.
    sys.pycache_prefix = str(out / "_unused_bytecode")

    import numpy as np
    import scipy

    table["runtime"] = dict(
        python=sys.version.split()[0],
        numpy=np.__version__, scipy=scipy.__version__,
    )
    require(np.__version__ == "2.0.2", "NumPy version mismatch")
    require(scipy.__version__ == "1.13.1", "SciPy version mismatch")
    warnings.simplefilter("error")
    np.seterr(all="raise")

    base = load_verified("compare_onegap", sources)
    boundary = load_verified("compare_boundary", sources)
    require(boundary.BASE_SHA256 == HASHES["compare_onegap"],
            "boundary base digest mismatch")
    require(boundary.BASE_PATH == sources["compare_onegap"][0],
            "boundary base path mismatch")
    require(boundary.MC_PIN == PINS["scalar_mc_pin"],
            "scalar MC pin mismatch")
    require(base.ED_PIN == PINS["scalar_ed_pin"],
            "scalar ED pin mismatch")

    inference = load_verified("vector_inference", sources)
    io_module = load_verified("vector_io", sources)

    # vector_io initializes C.B through the pinned boundary loader.
    require(io_module.C is boundary and io_module.B is boundary.B,
            "inconsistent scalar helper binding")
    require(io_module.MC_PIN == PINS["mc_pin"] and
            io_module.ED_PIN == PINS["ed_pin"] and
            io_module.CONTRACT == PINS["contract"] and
            io_module.SCHEMA_SHA256 == PINS["ed_schema_sha256"] and
            io_module.SCALAR_MC == PINS["scalar_mc_pin"] and
            io_module.SCALAR_ED == PINS["scalar_ed_pin"] and
            io_module.BOUNDARY_SHA == HASHES["compare_boundary"] and
            io_module.BASE_SHA == HASHES["compare_onegap"],
            "inconsistent I/O provenance")
    require(boundary.STAGES == base.STAGES == inference.STAGES ==
            io_module.STAGES == STAGES, "inconsistent stage order")
    require(boundary.B.MC_PIN == PINS["scalar_mc_pin"] and
            boundary.B.ED_PIN == PINS["scalar_ed_pin"],
            "loaded scalar provenance mismatch")
    require(boundary.B.SETTINGS == base.SETTINGS and
            all(inference.SETTINGS[s] == base.SETTINGS[s][:3]
                for s in STAGES), "inconsistent stage settings")
    require(callable(io_module.load_stage) and callable(inference.evaluate),
            "missing comparison interface")

    warnings.simplefilter("error")
    np.seterr(all="raise")
    return io_module, inference, base.SETTINGS


def exception_info(exc):
    return dict(
        type=type(exc).__module__ + "." + type(exc).__qualname__,
        message=str(exc),
        traceback=traceback.format_exc(),
    )


def blank_stage(stage, state):
    return dict(stage=stage, state=state, passed=None, errors=[])


def validate_json(value):
    json.dumps(value, allow_nan=False)


def compare_stage(stage, root, doc, settings, previous, refs,
                  io_module, inference):
    record = blank_stage(stage, "FAIL")
    record["passed"] = False
    phase = "authorization"
    try:
        errors = authorize(stage, doc, settings)
        if errors:
            record["errors"] = errors
            record["failure"] = "UNVERIFIED_OR_UNAUTHORIZED_INPUTS"
            return record, None

        index = STAGES.index(stage)
        require(
            (index == 0 and previous is None) or
            (index > 0 and isinstance(previous, dict) and
             previous.get("stage") == STAGES[index - 1] and
             previous.get("passed") is True and
             previous.get("eligible") is True and
             previous.get("prefix_passed") is True),
            "missing or unsuccessful authorized predecessor",
        )

        phase = "load_stage"
        report = io_module.load_stage(stage, root, refs)
        record["input_report"] = report
        require(isinstance(report, dict), "invalid input report")
        require(type(report.get("eligible")) is bool,
                "invalid input eligibility")
        require(isinstance(report.get("errors"), list) and
                all(isinstance(e, str) for e in report["errors"]),
                "invalid input errors")
        require("trial" in report and "normalization" in report,
                "missing input diagnostics")
        validate_json(report)
        validate_json(refs)

        record["errors"] = ["input: " + e for e in report["errors"]]
        inputs = report["inputs"]
        trial = report["trial"]
        require(isinstance(inputs, dict) and isinstance(trial, dict) and
                type(trial.get("passed")) is bool,
                "invalid primary inputs or trial diagnostics")
        eligible = (report["eligible"] and not report["errors"] and
                    trial["passed"] is True)

        phase = "main_statistics"
        main = trial["windows"]["main"]
        reason = None
        if main is None:
            require("V" not in inputs,
                    "vector estimate supplied without main statistics")
            reason = "UNDEFINED_VECTOR_MAIN_ESTIMATE"
        else:
            energy = main["energy"]
            se = energy["se"]
            require(type(se) in (int, float) and math.isfinite(se) and se >= 0,
                    "invalid vector main standard error")
            require(inputs["V"]["mc"] == dict(value=energy["value"], se=se),
                    "vector input and main statistics disagree")
            if se == 0:
                reason = "ZERO_VECTOR_MAIN_ENERGY_SE"

        if reason is not None:
            require(trial["passed"] is False and
                    report["eligible"] is False and report["errors"],
                    "unreported vector main statistics failure")
            record.update(
                failure="FAILED_STATISTICS", failure_phase=phase,
                eligible=False, prefix_passed=True,
                inference_attempted=False,
            )
            record["errors"].append(reason)
            return record, None

        phase = "evaluate"
        evaluation = inference.evaluate(
            stage, inputs, previous, eligible,
        )
        require(isinstance(evaluation, dict), "invalid evaluation")
        require(evaluation.get("stage") == stage,
                "evaluation stage mismatch")
        require(type(evaluation.get("passed")) is bool and
                evaluation.get("eligible") is eligible and
                evaluation.get("prefix_passed") is True,
                "invalid evaluation eligibility or prefix")
        require(isinstance(evaluation.get("errors"), list) and
                all(isinstance(e, str) for e in evaluation["errors"]),
                "invalid evaluation errors")
        require(isinstance(evaluation.get("rows"), dict) and
                set(evaluation["rows"]) == set("GSVABR"),
                "incomplete evaluation rows")
        require(not evaluation["passed"] or
                (eligible and not evaluation["errors"] and
                 all(row.get("passed") is True
                     for row in evaluation["rows"].values())),
                "inconsistent positive stage decision")

        if stage == "fine":
            final = evaluation.get("final")
            require(isinstance(final, dict) and
                    final.get("stage_passed") is evaluation["passed"] and
                    isinstance(final.get("gaps"), dict) and
                    set(final["gaps"]) == {"A", "B"} and
                    isinstance(final.get("ratio"), dict) and
                    final.get("scalar_verdict_external") is True,
                    "incomplete fine assessment")

            phase = "scalar_final_qualification"
            locked = report["scalar_final"]
            require(isinstance(locked, dict) and
                    all(isinstance(locked.get(k), str) and locked[k]
                        for k in ("finite_setting_status", "ed_status",
                                  "projected_status")),
                    "missing locked scalar assessment")
            scalar = final["gaps"]["A"]
            require(scalar.get("scalar_verdict_external") is True,
                    "missing external scalar verdict designation")
            final["scalar_final"] = locked
            scalar["conditional_statuses"] = {
                key: scalar[key] for key in (
                    "finite_setting_status", "ed_status", "projected_status")
            }
            for key in scalar["conditional_statuses"]:
                scalar[key] = locked[key]

            ratio = final["ratio"]
            require(isinstance(ratio.get("blockers"), list) and
                    isinstance(ratio.get("projected_status"), str),
                    "incomplete ratio assessment")
            if locked["projected_status"] != "RESOLVED_POSITIVE_MC_GAP":
                ratio["blockers"].append(
                    "LOCKED_SCALAR_GAP: " + locked["projected_status"])
                if ratio["projected_status"] == "RESOLVED_POSITIVE_MC_RATIO":
                    ratio["projected_status"] = "UNRESOLVED_RATIO"
        else:
            require("final" not in evaluation, "premature final assessment")

        validate_json(evaluation)
        record.update(evaluation)
        record["input_report"] = report
        record["errors"] = (
            ["input: " + e for e in report["errors"]] +
            list(evaluation["errors"])
        )
        record["passed"] = eligible and evaluation["passed"]
        record["state"] = "PASS" if record["passed"] else "FAIL"
        return record, evaluation

    except Exception as exc:
        record.update(
            state="FAIL", passed=False, failure="COMPARISON_ERROR",
            failure_phase=phase, exception=exception_info(exc),
        )
        record["errors"].append(phase + ": " + str(exc))
        return record, None


def json_text(value):
    return json.dumps(value, allow_nan=False, indent=2, sort_keys=True) + "\n"


def write_exclusive(path, text):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(text)


def stopped_status(through):
    return dict(
        through=through, precheck_passed=False, stages={},
        next_permission=None, decision="STOP_AND_DIAGNOSE",
        final_assessment_available=False, automatic_escalation=False,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--through", required=True,
                        choices=("precheck",) + STAGES)
    for name in ("inputs", "precheck", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()

    warnings.simplefilter("error")
    if not args.out.is_absolute():
        return 1
    try:
        args.out.mkdir(mode=0o700, exist_ok=False)
    except OSError:
        return 1

    status = stopped_status(args.through)
    limit = -1 if args.through == "precheck" else STAGES.index(args.through)
    table = dict(
        PINS, through=args.through, module_sha256={},
        precheck_errors=[], stages={}, references={}, final=None,
    )

    try:
        digest = sha256(HERE.read_bytes())
        table["comparator_sha256"] = digest
        doc = read_attestation(args.precheck, table)
        table["precheck_errors"] = precheck(doc, digest)
        if not table["precheck_errors"]:
            io_module, inference, settings = dependencies(table, args.out)
            status["precheck_passed"] = True
    except Exception as exc:
        table["precheck_errors"].append(str(exc))
        table["precheck_exception"] = exception_info(exc)

    proceed = status["precheck_passed"]
    previous = None
    for index, stage in enumerate(STAGES):
        if index > limit:
            record = blank_stage(stage, "NOT_YET_AUTHORIZED")
        elif not proceed:
            record = blank_stage(stage, "BLOCKED_PREREQUISITE")
        else:
            record, evaluation = compare_stage(
                stage, args.inputs, doc, settings, previous,
                table["references"], io_module, inference,
            )
            proceed = record["passed"] is True
            if stage == "fine" and evaluation is not None:
                table["final"] = evaluation["final"]
                status["final_assessment_available"] = True
            if proceed:
                previous = evaluation

        table["stages"][stage] = record
        status["stages"][stage] = record["state"]

    if proceed:
        if limit < len(STAGES) - 1:
            status["next_permission"] = STAGES[limit + 1]
            status["decision"] = "ELIGIBLE_FOR_NEXT_STAGE_APPROVAL"
        else:
            status["decision"] = "FINAL_REPORT_ONLY"

    try:
        comparison_text = json_text(table)
    except Exception as exc:
        # Preserve sealed diagnostic evidence even for a broken helper
        # serialization contract. Never publish a successful status here.
        proceed = False
        status.update(
            decision="STOP_AND_DIAGNOSE", next_permission=None,
            final_assessment_available=False,
        )
        comparison_text = json_text(dict(
            through=args.through,
            failure="INVALID_SEALED_REPORT",
            exception=exception_info(exc),
            evidence_repr=repr(table),
        ))

    try:
        write_exclusive(args.out / "comparison.json", comparison_text)
        write_exclusive(args.out / "status.json", json_text(status))
    except Exception:
        return 1
    return 0 if proceed else 1


if __name__ == "__main__":
    sys.exit(main())
