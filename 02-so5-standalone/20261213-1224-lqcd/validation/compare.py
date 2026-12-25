"""Compare a verified blind PQMC result with an explicit ED channel table.

dqcp-ed-gaps/1 requires schema, source, model and channels. The model carries
n, g, model, convention, unit and relatives. Each channel maps to a level
identifier, ell, delta_sz, weight and gap. The source must identify the lowest
positive excitation above the ground state with nonzero spectral weight for
that operator. Quantum numbers refer to the early insertion in docs/physics.md.
Missing references are omitted. No spectra, fitting or level searches here.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

from frontend.operators import widths


def _unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate ED JSON key")
    return obj


def _text(value):
    return isinstance(value, str) and value.isprintable() and bool(value.strip())


def _magnitude(value, *, allow_zero=False):
    return (type(value) in (int, float) and 0 <= value <= sys.float_info.max
            and (allow_zero or value > 0))


def _sectors(model):
    # Counts of spin-raising bilinears, irrespective of the valley matrix.
    change = dict(phi_perp=1, dphi=1, ddphi=1, current_J=1, dJ=1,
                  phi_para=0, tensor_T=2, dT=2)
    sectors = {name: (width//2, change[name]) for name, width in widths(model["n"])}
    sectors.update({f"singlet_{k}": (0, 0) for k in model["relatives"]})
    return sectors


def _reference(data, model, channels):
    ed = json.loads(data.decode("utf-8"), object_pairs_hook=_unique)
    if (not isinstance(ed, dict) or set(ed) != {"schema", "source", "model", "channels"}
            or ed["schema"] != "dqcp-ed-gaps/1" or not _text(ed["source"])):
        raise ValueError("expected dqcp-ed-gaps/1 with a source")

    expected = dict(n=model["n"], g=model["g"], unit=model["unit"],
                    model=model["versions"]["model"], convention=model["versions"]["convention"],
                    relatives=model["relatives"])
    m = ed["model"]
    if (m != expected or type(m["n"]) is not int or type(m["g"]) not in (int, float)
            or any(type(k) is not int for k in m["relatives"])):
        raise ValueError("ED model, units or operator conventions differ from frozen results")

    rows = ed["channels"]
    if not isinstance(rows, dict) or not rows.keys() <= channels.keys():
        raise ValueError("ED channels must use frozen channel names")
    sectors = _sectors(model)
    for name, row in rows.items():
        if (not isinstance(row, dict) or set(row) != {"level", "ell", "delta_sz", "weight", "gap"}
                or not _text(row["level"]) or not _magnitude(row["weight"]) or not _magnitude(row["gap"])
                or type(row["ell"]) is not int or type(row["delta_sz"]) is not int
                or sectors.get(name) != (row["ell"], row["delta_sz"])):
            raise ValueError(f"invalid ED level, sector, weight or gap for {name}")
    return ed


def compare(results, expected_sha256, ed_path, output):
    """Read ED only after verification and exclusively create a separate report."""
    from frontend.blind import read_results

    results = Path(results)
    frozen = read_results(results, expected_sha256)
    model, channels = frozen["model"], frozen["channels"]
    for name, entry in channels.items():
        if entry["status"] == "PASS":
            se = entry["se"]
            if not _magnitude(entry["gap"]) or (se is not None and not _magnitude(se, allow_zero=True)):
                raise ValueError(f"invalid frozen gap or standard error for {name}")

    dest = Path(output)
    dest = dest.parent.resolve(strict=True)/dest.name
    if results.resolve() in dest.parents or Path(__file__).resolve().parents[1] in dest.parents:
        raise ValueError("choose a new report outside the frozen results and source tree")

    data = Path(ed_path).read_bytes()
    ed = _reference(data, model, channels)
    rows = {}
    for name, entry in channels.items():
        ref = ed["channels"].get(name)
        passed = entry["status"] == "PASS"
        if not passed:
            status = "PQMC_NOT_PASS"
        elif ref is None:
            status = "MISSING_ED"
        else:
            status = "COMPARED"
        rows[name] = dict(status=status, pqmc_status=entry["status"], ed=ref,
                          pqmc_gap=entry["gap"] if passed else None,
                          pqmc_se=entry["se"] if passed else None,
                          difference=entry["gap"] - ref["gap"] if status == "COMPARED" else None)
    report = dict(schema="dqcp-gap-comparison/1", results_sha256=expected_sha256,
                  ed_sha256=sha256(data).hexdigest(), source=ed["source"], model=model,
                  counts=dict(Counter(row["status"] for row in rows.values())), channels=rows,
                  scope=("Difference is PQMC minus ED in V0. PQMC SE covers sampling only. "
                         "Projection, time step, fit bias and ED errors remain separate. "
                         "No significance test or physical acceptance decision."))
    payload = json.dumps(report, sort_keys=True, indent=2, allow_nan=False).encode() + b"\n"
    with dest.open("xb") as stream:
        stream.write(payload)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", metavar="RESULTS_DIR")
    parser.add_argument("expected_sha256", metavar="EXPECTED_SHA256")
    parser.add_argument("ed_path", metavar="ED_JSON")
    parser.add_argument("output", metavar="NEW_OUTPUT")
    args = parser.parse_args()
    try:
        report = compare(**vars(args))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(report["counts"], sort_keys=True))


if __name__ == "__main__":
    main()
