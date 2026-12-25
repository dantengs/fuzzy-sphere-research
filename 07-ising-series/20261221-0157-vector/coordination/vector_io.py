"""vector_io.py — sealed primary-input validation for the vector comparison.

Caller authenticates source snapshots, schemas, input hashes, execution
attestations and independent verification before importing or calling this
module. No stage authorization, inference, publication or file writes here.
"""

import math
import re
import sys
from pathlib import Path

import compare_boundary as C


MC_PIN = "b4512513e3816ed1af1f253fc01e4a49e5cc3602"
ED_PIN = "d138b4d0245e42770053b0930b866b59e44241ef"
SCHEMA_SHA256 = "69dd3412334f88d7a339d9a62740a4bae8b10475fc3e164e4698cfc05aeb537b"
CONTRACT = "E6DBCDB4DF1CF654E14CCC5CA366E7A9E2942D1682D4D0E8ED5737FFB4927D86"
SCALAR_MC = "a8d64d40633395c92c1ddf7126e63dffc735c584"
SCALAR_ED = "4b38d211788554bb598158ecfc089fcd439865bc"
PARENT = "A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A"
SCALAR_SCHEMA = "8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6"
BOUNDARY_SHA = "3559fc72fb4f7c515ef0eed342420117f8f831162d1f40f8804a66d0873be02f"
BASE_SHA = "101fab7bccb4049e18e8022d9f38e4efa0e6f44dd976c7f600b7d1225d0f15fc"

require = C.require
require(C.digest(Path(C.__file__)) == BOUNDARY_SHA and
        C.BASE_SHA256 == BASE_SHA and C.MC_PIN == SCALAR_MC,
        "boundary helper provenance mismatch")
C.B = B = C.load_base()
require(B.ED_PIN == SCALAR_ED and B.CONTRACT == PARENT and
        B.SCHEMA_SHA256 == SCALAR_SCHEMA and B.MC_PIN == SCALAR_MC,
        "scalar helper provenance mismatch")

STAGES = C.STAGES
NAMES = {"G": "even", "S": "odd", "A": "gap"}
REAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
COUNT = re.compile(r"(?:0|[1-9][0-9]*)")
STATES = ("supported", "unresolved", "absent_or_unresolved", "cluster_only")


def _same(x, y):
    if type(x) is not type(y):
        return False
    if isinstance(x, dict):
        return x.keys() == y.keys() and all(_same(x[k], y[k]) for k in x)
    if isinstance(x, list):
        return len(x) == len(y) and all(_same(a, b) for a, b in zip(x, y))
    return x == y


def _real(token):
    require(type(token) is str and REAL.fullmatch(token) is not None,
            "malformed ED real")
    value = B.real(token)
    if value == 0.0:
        significand = re.split(r"[eE]", token, maxsplit=1)[0]
        require(not any(c in "123456789" for c in significand),
                "nonzero ED real underflowed to binary64 zero")
    return value


def _count(token):
    require(COUNT.fullmatch(token) is not None, "malformed ED count")
    return int(token)


def _normal(x):
    x = B.number(x)
    require(x == 0 or abs(x) >= sys.float_info.min, "subnormal MC scalar")
    return x


def _estimate(value, uncertainty):
    value, uncertainty = B.number(value), B.number(uncertainty)
    require(uncertainty >= 0, "negative ED uncertainty")
    return dict(value=value, uncertainty=uncertainty)


def _mc(item):
    require(isinstance(item, dict) and set(item) == {"value", "se"},
            "invalid MC estimate schema")
    value, se = B.number(item["value"]), B.number(item["se"])
    require(se >= 0, "negative MC standard error")
    return dict(value=value, se=se)


def _rows(path, tags, lengths):
    lines = path.read_text(encoding="utf-8").splitlines()
    require(len(lines) == len(tags), "missing or extra ED records")
    rows = [line.split(",") for line in lines]
    for row, tag, length in zip(rows, tags, lengths):
        require(row[0] == tag and len(row) == length and
                all(x and x == x.strip() and '"' not in x for x in row),
                "invalid ED record: " + tag)
    return rows


def _vector_reference(path, key, prior):
    rows = _rows(path, ("meta", "assembly", "trial", "restriction",
                        "vector", "finite", "complete"),
                 (19, 10, 3, 7, 14, 9, 1))
    meta, assembly, trial, restriction, vector, finite, _ = rows
    require(meta == [
        "meta", ED_PIN, CONTRACT, "1.11.7", "2.0.1", key,
        "5", "5", "3.160", "9.5", "2.0", "absolute_total",
        "sum_mi_Di_over_sqrt10", "half_beta", "1", "0", "-1",
        SCALAR_ED, PARENT], "vector ED provenance or convention mismatch")

    n, dim, expected = map(_count, assembly[1:4])
    require(n == math.comb(10, 5) and 0 < dim == expected <= n,
            "vector ED basis or sector dimension")
    defects = list(map(_real, assembly[4:]))
    require(all(0 <= x < (1e-10 if i == 1 else 1e-9)
                for i, x in enumerate(defects)), "vector ED assembly defects")
    phase, charge = map(_real, trial[1:])
    require(0 <= phase < 1e-10 and 0 <= charge < 1e-9,
            "vector ED trial defects")
    leak, ob, gamma, norm, allowance, augmented = map(_real, restriction[1:])
    require(0 <= leak < 1e-9 and 0 <= ob < 1e-10 and
            gamma > 0 and norm > 0 and augmented >= allowance >= 0,
            "vector ED restriction diagnostics")

    energy = _real(vector[1])
    dimension, multiplicity = map(_count, vector[2:4])
    width = _real(vector[4])
    sep = "Inf" if vector[5] == "Inf" else _real(vector[5])
    residual, orth, eta, weight, low, high = map(_real, vector[6:12])
    state, rotational = vector[12], _count(vector[13])
    require(dimension == dim and 1 <= multiplicity <= dim and
            rotational == 3 * multiplicity, "vector ED multiplicity")
    require((sep == "Inf" and multiplicity == dim) or
            (sep != "Inf" and multiplicity < dim and sep > 0),
            "vector ED separation")
    require(0 <= residual < 1e-9 and 0 <= orth < 1e-10 and
            eta >= 0 and 0 <= width <= 2 * eta and
            (multiplicity != 1 or width == 0),
            "vector ED eigensystem diagnostics")
    require(0 <= low <= high <= 1 and 0 <= weight <= 1 + 1e-9 and
            state in STATES, "vector ED support schema")
    resolved = sep == "Inf" or sep > 4 * eta
    if state == "supported":
        require(resolved and multiplicity == 1 and weight > 0 and low > 0,
                "inconsistent supported vector target")
    elif state == "cluster_only":
        require(resolved and multiplicity > 1 and low > 0,
                "inconsistent cluster_only vector target")
    elif state == "unresolved":
        require(not resolved, "inconsistent unresolved vector target")
    else:
        require(resolved and low == 0,
                "inconsistent absent_or_unresolved vector target")

    beta, theta, z, e, r, u, uz, delta = map(_real, finite[1:])
    require(beta == float(key) and theta == beta / 2,
            "vector ED beta or theta")
    require(z >= sys.float_info.min and 0 <= r < 1e-9 and
            u >= 0 and uz >= 0 and delta >= 0,
            "vector ED finite diagnostics")
    require(e >= energy - B.number(u + eta),
            "vector ED finite energy below numerical lower limit")

    support = dict(state=state, dimension=dim, multiplicity=multiplicity,
                   rotational_count=rotational, width=width, separation=sep,
                   residual=residual, orth=orth, weight=weight, low=low, high=high)
    parsed = dict(
        beta=beta, theta=theta, finite=_estimate(e, u),
        asymptotic=_estimate(energy, eta), support=support,
        assembly=dict(n=n, dimension=dim, expected=expected,
                      signs=defects[0], herm=defects[1], comm=defects[2],
                      pairerror=defects[3], algebra=defects[4], sector=defects[5]),
        trial=dict(phase=phase, charge=charge),
        restriction=dict(leak=leak, ob=ob, gamma=gamma, Mnorm=norm,
                         A=allowance, Ar=augmented),
        Z=z, u_Z=uz, r=r, delta=delta)
    for old in prior.values():
        for field in ("asymptotic", "support"):
            require(_same(parsed[field], old["parsed"][field]),
                    "inconsistent repeated vector ED " + field)
    result = B.clean(dict(rows=rows, parsed=parsed))
    if key in prior:
        require(_same(result, prior[key]), "changed equal-beta vector reference")
    return result


def _scalar_reference(path, key, prior):
    rows = _rows(path, ("meta", "assembly", "global", "odd", "gap",
                        "finite", "complete"), (15, 5, 13, 13, 3, 13, 1))
    for row in rows[2:4]:
        require(row[12] in STATES, "unknown scalar support state")
        require(row[12] == "supported", row[0] + " support: " + row[12])
        _count(row[2])
        _count(row[3])
        for i in (1, 4, 5, 6, 7, 8, 9, 10, 11):
            if i != 5 or row[i] != "Inf":
                _real(row[i])
    _count(rows[1][1])
    for fields in (rows[0][6:11], rows[1][2:], rows[4][1:], rows[5][1:]):
        for token in fields:
            _real(token)
    parsed = B.parse_reference(rows, key)
    for name in C.TRIALS:
        support = parsed["support"][name]
        require(0 < support["weight"] <= 1 + 1e-9,
                "invalid scalar support weight: " + name)
    result = dict(valid=True, errors=[], rows=rows,
                  support_states=[[r[0], r[12]] for r in rows[2:4]],
                  parsed=parsed)
    for old in prior.values():
        for field in ("asymptotic", "support"):
            require(_same(parsed[field], old["parsed"][field]),
                    "inconsistent repeated scalar ED " + field)
    if key in prior:
        require(_same(result, prior[key]), "changed equal-beta scalar reference")
    return B.clean(result)


def _scalar_trial(stat, name, discard):
    C.metadata(stat, dict(passed=True, errors=[], iid_count=C.M))
    checks = stat["checks"]
    required = {
        "main_positive_energy_se", "short_positive_energy_se",
        "first_positive_energy_se", "last_positive_energy_se",
        "positive_iid_se", "weight_ess", "weight_share",
        "influence_ess", "influence_share", "denominator_significance",
        "bias", "maximum_deletion", "main_short_ratio", "main_iid_ratio",
        "halves_energy", "halves_denominator"}
    require(set(checks) == required and all(v is True for v in checks.values()),
            "missing or failed scalar diagnostics: " + name)
    windows = stat["windows"]
    require(set(windows) == {"main", "short", "first", "last"},
            "scalar window schema")
    for key, block, blocks in (("main", 32, 16), ("short", 16, 32),
                               ("first", 32, 8), ("last", 32, 8)):
        w = windows[key]
        C.metadata(w, dict(block=block, blocks=blocks))
        require(B.number(w["min_delete_denominator"]) > 0,
                "scalar deleted denominator")
        for field in ("energy", "denominator"):
            item = w[field]
            B.number(item["value"])
            B.number(item["bias"])
            require(B.number(item["se"]) >= 0 and
                    B.number(item["max_delete"]) >= 0, "scalar window statistics")
        require(w["energy"]["se"] > 0 and w["denominator"]["value"] > 0,
                "scalar window denominator or energy SE")
    main = windows["main"]
    e, d = main["energy"], main["denominator"]
    require(d["value"] > 5 * d["se"] and abs(e["bias"]) <= 0.5 * e["se"]
            and e["max_delete"] <= 2 * e["se"], "scalar main diagnostics")
    iid = B.number(stat["iid_se"])
    require(iid > 0, "scalar iid SE")
    for key, divisor in (("main_short_ratio", windows["short"]["energy"]["se"]),
                         ("main_iid_ratio", iid)):
        ratio = B.number(stat[key])
        require(0.5 <= ratio <= 2 and ratio == e["se"] / divisor,
                "scalar SE ratio: " + key)
    for key in ("weight", "influence"):
        item = stat[key]
        require(64 <= B.number(item["ess"]) <= C.M and
                0 < B.number(item["maximum_share"]) <= 1 / 8,
                "scalar concentration: " + key)
    for key in ("energy", "denominator"):
        test = stat["halves"][key]
        first_se = windows["first"][key]["se"]
        last_se = windows["last"][key]["se"]
        require(type(first_se) is float and type(last_se) is float,
                "invalid scalar half SE type: " + key)
        se = math.hypot(first_se, last_se)
        # The pinned helper subtracts exact paired estimates before rounding.
        # Preserve its authenticated signed contrast, including exact-zero
        # evidence supplied by the original successful half screen.
        delta = B.number(test["delta"])
        expected = B.screen(delta, se)
        require(_same(test, expected) and test["passed"] is True,
                "inconsistent scalar half contrast: " + key)
    labels = stat["labels"]
    C.metadata(labels, dict(descriptive_only=True, label_order=[0, 1, 2]))
    for key, size in (("discarded_counts", discard), ("retained_counts", C.M),
                      ("recorded_counts", discard + C.M)):
        counts = labels[key]
        require(isinstance(counts, list) and len(counts) == 3 and
                all(type(x) is int and x >= 0 for x in counts) and
                sum(counts) == size, "scalar label counts: " + key)
    require(labels["count_j"] == labels["retained_counts"] and
            labels["recorded_counts"] == [
                a + b for a, b in zip(labels["discarded_counts"],
                                      labels["retained_counts"])],
            "inconsistent scalar label counts")
    return dict(value=e["value"], se=e["se"])


def _scalar_stage(stage, root, references, previous):
    directory = root / "scalar" / stage
    table = B.clean(B.load_json(directory / "comparison.json"))
    status = B.clean(B.load_json(directory / "status.json"))
    index = STAGES.index(stage)
    last = index == len(STAGES) - 1
    C.metadata(table, dict(through=stage, mc_pin=SCALAR_MC, ed_pin=SCALAR_ED,
                           contract=PARENT, ed_schema_sha256=SCALAR_SCHEMA,
                           comparator_sha256=BOUNDARY_SHA, base_sha256=BASE_SHA,
                           precheck_errors=[]))
    C.metadata(status, dict(through=stage, precheck_passed=True,
                            automatic_escalation=False,
                            final_assessment_available=last,
                            next_permission=None if last else STAGES[index + 1],
                            decision="FINAL_REPORT_ONLY" if last else
                            "ELIGIBLE_FOR_NEXT_STAGE_APPROVAL"))
    require(set(table["stages"]) == set(status["stages"]) == set(STAGES),
            "scalar prefix stage schema")
    for i, name in enumerate(STAGES):
        expected = "PASS" if i <= index else "NOT_YET_AUTHORIZED"
        record = table["stages"][name]
        require(status["stages"][name] == expected and
                record["state"] == expected and record["stage"] == name,
                "scalar prefix state mismatch: " + name)
        if i <= index:
            C.metadata(record, dict(passed=True, errors=[], mc_metadata_valid=True))
        else:
            require(record["passed"] is None, "unexpected scalar future decision")
        if i < index:
            require(_same(record, previous[name]),
                    "changed locked scalar prefix: " + name)

    require(_same(table["references"], references),
            "scalar comparison references differ from independent ED records")
    if last:
        require(type(table["final"]) is dict,
                "missing locked scalar final assessment")
    else:
        require(table["final"] is None, "premature scalar final assessment")

    record = table["stages"][stage]
    beta, dt, discard, key = B.SETTINGS[stage]
    require(record["ed_beta"] == key and set(record["rows"]) == set(B.OBS)
            and set(record["trials"]) == set(C.TRIALS),
            "scalar stage schema or reference key")
    ref = references[key]["parsed"]
    summary = record["summary"]
    C.metadata(summary, dict(method="boundary-v1", stage=stage,
                             stream=301 + index, N=5, Ne=5, h=3.160,
                             V0=9.5, V1=2.0, beta=beta, dt=dt, discard=discard,
                             keep=C.M, rng="PCG64", numpy="2.0.2",
                             raw_moments="reduced", summary_Z_K="absolute",
                             columns=["index", "orders", "left", "right",
                                      "label", "D", "K"]))
    require(isinstance(summary["python"], str) and
            summary["python"].split()[:1] == ["3.9.25"], "scalar Python version")
    inputs = {}
    for symbol, name in NAMES.items():
        row = record["rows"][name]
        C.metadata(row, dict(stage=stage, observable=name, beta=beta, dt=dt,
                             discard=discard, keep=C.M, errors=[]))
        m = _mc(row["mc"])
        require(m["se"] > 0, "nonpositive locked scalar SE: " + name)
        f, a = ref["finite"][name], ref["asymptotic"][name]
        require(_same(row["finite_ed"], f) and _same(row["asymptotic_ed"], a),
                "locked scalar ED mismatch: " + name)
        p, u = f["value"] - a["value"], f["uncertainty"] + a["uncertainty"]
        test = B.screen(m["value"] - f["value"], m["se"], f["uncertainty"])
        require(test["passed"] and _same(row["finite_comparison"], test) and
                _same(row["projection"], dict(delta=p, uncertainty=u,
                                              allowance=abs(p) + u)) and
                _same(row["asymptotic_comparison"], dict(
                    delta=m["value"] - a["value"], mc_se=m["se"],
                    ed_uncertainty=a["uncertainty"])),
                "inconsistent locked scalar comparison: " + name)

        change = None
        if index:
            old = previous[STAGES[index - 1]]["rows"][name]["mc"]
            delta = m["value"] - old["value"]
            se = math.hypot(m["se"], old["se"])
            change = dict(previous=STAGES[index - 1], delta=delta, se=se)
            if stage in ("warm", "fine"):
                change.update(B.screen(delta, se))
                require(change["passed"], "failed locked scalar contrast: " + name)
            if last:
                change["sensitivity"] = abs(delta) + 4 * se
        require(_same(row["stage_difference"], change),
                "locked scalar stage difference mismatch: " + name)

        if name in C.TRIALS:
            i = C.TRIALS.index(name)
            info, _, _, _ = C.trial_metadata(summary, i)
            stat = record["trials"][name]
            require(_same(m, _scalar_trial(stat, name, discard)),
                    "scalar row and locked main window disagree: " + name)
            rebuilt = stat["reconstructed"]
            for field in ("D_reduced", "K_reduced", "Z", "K", "E"):
                require(B.number(rebuilt[field]) == B.number(info[field]),
                        "scalar reconstructed summary mismatch: " + field)
            z = ref["norms"][i]
            require(_same(row["normalization"], dict(
                mc=rebuilt["Z"], ed=z, delta=rebuilt["Z"] - z,
                descriptive_only=True)), "scalar normalization mismatch: " + name)
        inputs[symbol] = dict(mc=m, finite_ed=f, asymptotic_ed=a)

    g, s, gap = (inputs[k]["mc"] for k in ("G", "S", "A"))
    require(gap["value"] == s["value"] - g["value"] and
            gap["se"] == math.hypot(s["se"], g["se"]),
            "inconsistent locked scalar gap or shared-ground SE")
    require(B.number(summary["gap"]) ==
            summary["odd"]["E"] - summary["even"]["E"],
            "inconsistent locked scalar summary gap")
    if last:
        # The authenticated, pinned boundary comparator rejects any missing
        # or failed execution flag before a scalar stage can receive PASS.
        # Its signed comparison does not serialize the original attestation.
        # Recover only the implications of the verified scalar PASS prefix.
        chain_passed = all(
            status["stages"][name] == "PASS" and
            table["stages"][name]["passed"] is True and
            _same(table["stages"][name]["errors"], [])
            for name in STAGES)
        require(chain_passed, "unverified scalar execution prefix")
        execution = dict(mc_clean_exit=chain_passed,
                         ed_clean_exit=chain_passed,
                         no_warnings=chain_passed)
        expected = C.final_assessment(record, chain_passed, execution)
        require(_same(table["final"], expected),
                "locked scalar final assessment inconsistent with pinned comparator")
    return inputs, record, table["final"]


def _vector_trial(directory, stage):
    beta, dt, discard, _ = B.SETTINGS[stage]
    stream = 401 + STAGES.index(stage)
    doc = B.clean(B.load_json(directory / "summary.json"))
    expected = dict(method="vector-v1", stage=stage, stream=stream,
                    N=5, Ne=5, h=3.160, V0=9.5, V1=2.0,
                    beta=beta, dt=dt, discard=discard, keep=C.M,
                    rng="PCG64", numpy="2.0.2", raw_moments="reduced",
                    summary_Z_K="absolute",
                    columns=["index", "orders", "left", "right", "label", "D", "K"])
    C.metadata(doc, expected)
    require(set(doc) == set(expected) | {"python", "vector"} and
            isinstance(doc["python"], str) and
            doc["python"].split()[:1] == ["3.9.25"],
            "vector summary schema or Python version")
    layers = int(beta / dt)
    require(layers > 0 and layers % 2 == 0 and layers * dt == beta,
            "invalid vector midpoint mesh")
    info = doc["vector"]
    C.metadata(info, dict(seed=[20261221, stream, 2], parity=-1,
                          L=1, M=0, layers=layers))
    require(set(info) == {
        "seed", "parity", "L", "M", "layers", "H", "trial", "rate",
        "shift", "block_power", "absolute_prefactor", "D_reduced",
        "K_reduced", "Z", "K", "E"} and
        all(type(x) is int for x in info["seed"]), "vector trial schema")
    h, t = info["H"], info["trial"]
    require(isinstance(h, list) and len(h) == 3 and
            all(isinstance(row, list) and len(row) == 3 for row in h) and
            isinstance(t, list) and len(t) == 3, "vector folded model shape")
    h = [[_normal(x) for x in row] for row in h]
    require([_normal(x) for x in t] == [0.5, math.sqrt(3) / 2, 0.0] and
            all(h[i][j] == h[j][i] for i in range(3) for j in range(3)) and
            h[0][1] < 0 and h[1][2] < 0 and h[0][2] == 0,
            "invalid vector folded trial or Hamiltonian")
    shift = max(h[i][i] for i in range(3))
    power, q = info["block_power"], _normal(info["rate"])
    require(type(power) is int and power > 0 and power & (power - 1) == 0
            and q > 0 and _normal(info["shift"]) == shift,
            "invalid vector block metadata")
    factor = _normal(info["absolute_prefactor"])
    require(factor > 0 and factor == math.exp(beta * (q - shift)),
            "vector absolute prefactor mismatch")
    for field in ("D_reduced", "K_reduced", "Z", "K", "E"):
        _normal(info[field])
    require(info["D_reduced"] > 0 and info["Z"] > 0,
            "nonpositive vector summary normalization")

    d, k, orders, labels, discarded = C.read_trial(
        directory / "vector.jsonl", discard, layers)
    require(discarded[2] == 0 and sum(discarded) == discard and
            all(x in (0, 1) for x in labels), "invalid vector boundary label")
    for x in d + k:
        _normal(x)
    stat = C.trial_statistics(d, k, orders, beta, q, factor, info,
                              labels, discarded[:2] + [0])
    report = stat["labels"]
    for name, values in list(report.items()):
        if isinstance(values, list):
            require(len(values) == 3, "unexpected helper label schema: " + name)
            report[name] = values[:2]
    require(report["label_order"] == [0, 1] and
            sum(report["retained_counts"]) == C.M and
            sum(report["discarded_counts"]) == discard,
            "incomplete vector label accounting")
    return doc, stat


def load_stage(stage, root, refs):
    """Read one authenticated stage in prefix order. Return sealed evidence."""
    require(stage in STAGES, "unknown vector stage")
    require(isinstance(refs, dict), "invalid reference cache")
    index = STAGES.index(stage)
    old = refs.get("scalar_stages", {})
    require(set(old) == set(STAGES[:index]), "missing or repeated stage prefix")
    scalar = dict(refs.get("scalar", {}))
    vector = dict(refs.get("vector", {}))
    expected_keys = {B.SETTINGS[s][3] for s in STAGES[:index]}
    require(set(scalar) == set(vector) == expected_keys,
            "incomplete reference prefix")
    key = B.SETTINGS[stage][3]
    root = Path(root)
    try:
        scalar[key] = _scalar_reference(
            root / "scalar-ed" / key / "reference.csv", key, scalar)
        inputs, locked, final = _scalar_stage(stage, root, scalar, old)
        vector[key] = _vector_reference(
            root / "ed" / key / "reference.csv", key, vector)
        ref = vector[key]["parsed"]
        summary, trial = _vector_trial(root / "mc" / stage, stage)

        errors = ["V: " + message for message in trial["errors"]]
        state = ref["support"]["state"]
        if state != "supported":
            errors.append("vector ED support: " + state)
        main = trial["windows"]["main"]
        if main is None:
            errors.append("V: undefined main estimate")
        else:
            energy = main["energy"]
            inputs["V"] = dict(
                mc=_mc(dict(value=energy["value"], se=energy["se"])),
                finite_ed=ref["finite"], asymptotic_ed=ref["asymptotic"])

        z = trial["reconstructed"]["Z"]
        normalization = dict(mc=z, ed=ref["Z"], delta=z - ref["Z"],
                             ed_uncertainty=ref["u_Z"], descriptive_only=True)
        result = B.clean(dict(
            inputs=inputs, eligible=not errors and trial["passed"] is True,
            errors=errors, trial=trial, normalization=normalization,
            summary=summary, vector_reference=ref,
            scalar_rows=locked["rows"], scalar_trials=locked["trials"],
            scalar_final=final))
        # Commit only complete, JSON-safe evidence. Failed diagnostics remain
        # visible to the caller and cannot authorize a subsequent stage.
        refs.update(scalar=scalar, vector=vector,
                    scalar_stages={**old, stage: locked})
        return result
    except B.ERRORS + (AttributeError,) as exc:
        raise ValueError(stage + " primary input validation: " + str(exc)) from exc
