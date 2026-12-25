"""Portable arithmetic spot check of the three main curves, using stored decimal inputs.

Does not solve for a root or import NumPy, SciPy, fsdmrg or any archived code.
The full source, MPS identity and resource audit remains in deploy/predict/confirm.
"""
import argparse
from decimal import Decimal as D, localcontext
import json

from deploy import CASES, FOLDER, digest, files_of, need, review

DMRG = review.BASE/"calibration_n10/dmrg"
ROLES = ("vacuum", "current", "stress", "S")


def load(path):
    return json.loads(path.read_bytes(), parse_float=D)


def near(a, b):
    need(abs(a-b) < D("2e-13"), f"decimal check failed {a}, {b}")


def inputs(key, receipt, evidence, files):
    cold = {}
    for role in ("pair", "current", "stress"):
        name = key+"/"+role+".json"
        need(digest(DMRG/name) == files[name], "public readout digest")
        cold[role] = load(DMRG/name)
    g = cold["stress"]["g"]
    need(all(c["g"] == g and c["passed"] and c["N"] == 10 for c in cold.values()), "mixed point")
    need(digest(receipt) == evidence["sha256"], "wrong T receipt")
    data = files_of(receipt.read_bytes())
    result = {}
    for variant in ("cold", "ab", "spin"):
        if variant == "cold":
            t, dt = (cold["stress"][k][0] for k in ("energy", "slope"))
        else:
            check = json.loads(data[f"warm/{variant}/check.json"], parse_float=D)
            row = check["round"]
            need(check["g"] == g and row["sweeps"] == 4 and check["generation"] == 2 and
                 check["manifest"] == evidence[variant]["manifest"], "wrong saved T")
            t, dt = row["E"], row["slope"]
            need(max(abs(t-check["measured"]["H"]), abs(dt+check["measured"]["P"])) < D("1e-8"),
                 "T readback")
        def values(field, tval):
            v, s = cold["pair"][field]
            return [v, cold["current"][field][0], tval, s]
        result[variant] = (g, values("energy", t), values("slope", dt))
    return result


def verify(point, archived):
    g, e, s = point
    q, j, t, scalar = e
    dq, dj, dt, ds = s
    f, df = q-3*j+2*t, dq-3*dj+2*dt
    gap, dg = j-q, dj-dq
    r, delta = f/gap, 2*(scalar-q)/gap
    expected = dict(g=g, F=f, dF=df, R=r, dR=(df-r*dg)/gap, Delta_S=delta,
                    dDelta_S=(2*(ds-dq)-delta*dg)/gap)
    for key, value in expected.items():
        near(value, archived[key])
    for i, k in enumerate(ROLES):
        need(archived["energy"][k] == e[i] and archived["slope"][k] == s[i], "mixed channel")
    return r, delta


def root_residual(a, b, curve):
    x = curve["root"]
    low, high = a[0], b[0]
    need(low < x < high, "out of bounds")
    h = high-low
    u = (x-low)/h
    def value(y0, y1, d0, d1):
        return y0+u*(h*d0+u*(3*(y1-y0)-h*(2*d0+d1)+u*(2*(y0-y1)+h*(d0+d1))))
    q, j, t, scalar = (value(*params) for params in zip(a[1], b[1], a[2], b[2]))
    near(2*(scalar-q)/(j-q), curve["predicted"]["Delta_S"])
    residual = q-3*j+2*t
    near(residual, D(0))
    return residual


def check(ends_only):
    path = FOLDER/"proposal.json"
    need(CASES["confirm"]["proposal_sha256"] == digest(path), "changed proposal")
    p = load(path)
    a = inputs("lo", FOLDER/"low10-44772.tar.gz", p["warm"]["lo"], p["dmrg_sha256"])
    b = inputs("hi", review.PROOFS/"transfer10-a-44754.tar.gz", p["warm"]["hi"], p["dmrg_sha256"])
    if not ends_only:
        c = load(FOLDER/"confirmation.json")
        need(c["proposal_sha256"] == digest(path), "different seal")
        hold = inputs("confirm", FOLDER/f"hold10-{c['heldout']['job']}.tar.gz", c["heldout"], c["dmrg_sha256"])
    for v, curve in p["curves"]["final"].items():
        lo = verify(a[v], curve["rows"][0])
        hi = verify(b[v], curve["rows"][1])
        need(lo[0]*hi[0] < 0, "lost bracket")
        print(v, "decimal F at predicted root", f"{root_residual(a[v], b[v], curve):.3E}")
        if not ends_only:
            q = c["levels"]["final"][v]
            r, ds = verify(hold[v], q["actual"])
            need((abs(r) <= D(".0001")) == q["accepted"], "wrong acceptance")
            print(v, "actual R", f"{r:.12E}", "Delta_S", f"{ds:.12f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--endpoints-only", action="store_true")
    with localcontext() as ctx:
        ctx.prec = 45
        check(parser.parse_args().endpoints_only)
