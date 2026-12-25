"""Build a pilot input pack. This phase never samples or computes estimates."""
import hashlib
import math
import os
import struct
import sys
import warnings
from pathlib import Path

import numpy as np


def floats(values):
    """Canonical binary64 bit patterns, independent of host byte order."""
    a = np.asarray(values, dtype=np.float64)
    if not np.isfinite(a).all():
        raise ArithmeticError("Invalid represented model")
    return " ".join(struct.pack(">d", float(x)).hex() for x in a.flat)


def initial_state(seed):
    state = np.random.PCG64(seed).state
    if (state["bit_generator"] != "PCG64" or state["has_uint32"] != 0
            or state["uinteger"] != 0 or state["state"]["inc"] % 2 != 1):
        raise ArithmeticError("Invalid initial stream state")
    words = []
    for key in ("state", "inc"):
        x = state["state"][key]
        words.extend((f"{x >> 64:016x}", f"{x & ((1 << 64) - 1):016x}"))
    return " ".join(words + ["0", "0"])


def prepare(sector, stage):
    if (sys.implementation.name != "cpython" or sys.version_info[:3] != (3, 9, 25)
            or np.__version__ != "2.0.2"):
        raise RuntimeError("Unpinned preparation environment")
    if sector not in ("boundary", "vector") or stage != "pilot":
        raise ValueError("Only the named pilot entrypoints are allowed")

    warnings.simplefilter("error")
    np.seterr(all="raise")
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    if sector == "boundary":
        import boundary as mc
        slots = (0, 1)
    else:
        import vector as mc
        slots = (2,)

    stream, beta, dt, discard, keep = mc.STAGES[stage]
    layers = int(beta / dt)
    if layers <= 0 or layers % 2 or layers * dt != beta:
        raise ArithmeticError("Invalid midpoint mesh")
    lines = [
        "ISING-MC-STANDALONE-1", f"{sector} {stage}", "3.9.25 2.0.2",
        sys.version.encode("ascii").hex(), f"{stream} {discard} {keep} {layers}",
        floats((beta, dt, mc.HFIELD, mc.V0, mc.V1)),
    ]
    coefficients = mc.interaction()
    for slot in slots:
        if slot == 2:
            H, t, q, R, b = mc.model(coefficients, beta)
        else:
            H, t, q, R, b = mc.model(1 - 2 * slot, coefficients, beta)
        shift = float(np.max(np.diag(H)))
        c = np.sum(H * t[None, :], axis=1)
        if c[-1] == 0:
            raise ArithmeticError("Missing final insertion")
        mc.positive(q * dt)
        factor = mc.positive(math.exp(beta * (q - shift)))
        seed = [20261221, stream, slot]
        lines.extend((
            " ".join(map(str, [*seed, b])), initial_state(seed),
            floats((q, shift, factor)), floats(H), floats(t), floats(R), floats(c),
        ))
    body = ("\n".join(lines) + "\n").encode("ascii")
    return body + b"sha256 " + hashlib.sha256(body).hexdigest().encode("ascii") + b"\n"


def main(sector, stage, destination):
    path = Path(destination)
    if not path.is_absolute() or not path.parent.is_dir():
        raise ValueError("Absolute fresh pack path required")
    blob = prepare(sector, stage)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "wb") as stream:
        if stream.write(blob) != len(blob):
            raise OSError("Short pack write")


if __name__ == "__main__":
    main(*sys.argv[1:])
