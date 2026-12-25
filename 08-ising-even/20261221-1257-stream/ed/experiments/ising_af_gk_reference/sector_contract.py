"""Structural checks for the independent v3 producer. No solver dependencies."""
from math import comb, isfinite


# M=0 widths from the flavor triplet and singlet decompositions.
WIDTH = {"L0+": 2, "L0-": 1, "L1+": 0, "L1-": 1}
ACTIVE = {key: n for key, n in WIDTH.items() if n}


def sector_failures(dimension, counts, spectra, projected, finite):
    """Report discrepancies without changing or discarding any computed data."""
    errors = []
    if type(dimension) is not int or dimension != comb(4, 2):
        errors.append("dimension")
    if counts.keys() != WIDTH.keys():
        errors.append("multiplicities/labels")
    for label, width in WIDTH.items():
        count = counts.get(label)
        if type(count) is not int or count != (2 * int(label[1]) + 1) * width:
            errors.append("multiplicities/" + label)
    if (any(type(n) is not int for n in counts.values())
            or sum(counts.values()) != dimension):
        errors.append("multiplicities/total")

    def arrays(name, mapping):
        if mapping.keys() != ACTIVE.keys():
            errors.append(name + "/labels")
        for label, width in ACTIVE.items():
            values = mapping.get(label)
            key = name + "/" + label
            if type(values) is not list:
                errors.append(key + "/array")
                continue
            gap = width - len(values)
            if gap:
                errors.append(f"{key} unmatched missing={max(gap, 0)} extra={max(-gap, 0)}")
            if (any(type(x) not in (int, float) or not isfinite(x) for x in values)
                    or values != sorted(values)):
                errors.append(key + "/values")

    arrays("spectra", spectra)
    arrays("projected", projected)
    if type(finite) is not list or [row.get("beta") for row in finite] != [0.02, 0.04]:
        errors.append("finite/grid")
    for i, row in enumerate(finite):
        for kind in ("metric", "roots"):
            arrays(f"finite/{i}/{kind}", row.get(kind, {}))
    return errors
