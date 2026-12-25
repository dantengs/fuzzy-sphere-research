"""Independent capped projection audit, authored from source only.
No archive inspection or execution during authorship. Branch confirmation
relies on the dispatcher. The caller authenticates the entire ZIP externally.
Binary64 metric eigenspaces and Decimal contractions are used. A disagreement
or failed numerical test raises an exception. The caller masks exception text.
Tolerances describe numerical consistency and carry no physical interpretation.
"""
import csv
import io
import json
import math
import re
import warnings
import zipfile
from decimal import Decimal as D, Context, localcontext
from hashlib import sha256

import numpy as np
from scipy.linalg import eigh, eigvalsh, solve

CUTS = (1e-8, 1e-7, 1e-9)
KEYS = "SJT"
T = 1e-7
HEAD = ("N,leg,cut,depth,sector,root,rank_old,rank_new,old,new,rise,"
        "flag,loss,trace_loss,min_mass,upper,margin")


def need(ok):
    if not ok:
        raise ValueError


def sha(b):
    return sha256(b).hexdigest()


def unique(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs))
    return d


def decode(b):
    x = json.loads(b.decode("utf-8"), object_pairs_hook=unique)
    json.dumps(x, allow_nan=False)
    return x


def number(s):
    need(re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?", s))
    x = float(s)
    need(math.isfinite(x))
    return x


def pair(x, y):
    need(type(x) is type(y) is float and math.fsum((x, y)) == x)
    return D.from_float(x) + D.from_float(y)


def combine(x, y, shape):
    a, b = (np.asarray(v, object) for v in (x, y))
    need(a.shape == b.shape == shape)
    return np.frompyfunc(pair, 2, 1)(a, b)


def dec(a):
    return np.frompyfunc(lambda x: D.from_float(float(x)), 1, 1)(a)


def dbl(a):
    x = np.asarray(a, float)
    need(np.isfinite(x).all())
    return x


def records(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        ii = z.infolist()
        names = z.namelist()
        need(len(set(names)) == len(names) and not z.comment)
        need(sum(i.file_size for i in ii) < 256 * 1024**2)
        for i in ii:
            need(i.orig_filename == i.filename and not i.flag_bits)
            need(all(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", p)
                     for p in i.filename.split("/")))
        meta = decode(z.read("sources.json"))
        hashes = meta["files"]
        need(meta["schema"] == "so3-publication/2")
        need(names == sorted([*hashes, "sources.json"]))
        for name, h in hashes.items():
            need(sha(z.read(name)) == h)
        plan = decode(z.read("plan.json"))["stages"]
        used = set()
        seen = []

        def raw(name):
            path = "raw/" + name + ".json"
            need(path in hashes and path not in used)
            used.add(path)
            return decode(z.read(path))

        for letter, group in zip("cdef", meta["groups"], strict=True):
            prefix = "p" + letter
            stage = prefix + "_check1"
            name = prefix + "verify"
            need(group["stage"] == stage and group["raw"] == name)
            cfg = plan[stage]["jobs"][name]["cases"]
            audit = raw(name)
            rows = audit["assessments"]
            ns = group["sizes"]
            need(audit["schema"] == "so3-cap-audit/1")
            need(audit["verified"] is True and audit["checks"] == cfg["checks"])
            need(ns == cfg["sizes"] == audit["sizes"] == [x["n"] for x in rows])
            canon = json.dumps(rows, sort_keys=True, separators=(",", ":"),
                               allow_nan=False).encode()
            need(sha(canon) == audit["calibration"] == group["calibration"])
            need(set(audit["inputs"]) == set(cfg["inputs"]))
            proof = decode(z.read("evidence/proofs/" + stage + ".json"))
            need(proof["verified"] is True and proof["stage"] == stage)
            for k in [name, *audit["inputs"]]:
                need(proof["jobs"][k]["sha256"] == hashes["raw/"+k+".json"])
            src = {}
            for label, h in audit["inputs"].items():
                need(h == hashes["raw/"+label+".json"])
                doc = raw(label)
                case = cfg["inputs"][label]
                need(doc["label"] == label and doc["schema"] == "so3-cap/1")
                need(doc["case"] == case)
                need([(v["n"], v["sector"]) for v in doc["rows"]] ==
                     [(n, s) for n in case["sizes"] for s in case["sectors"]])
                if case["kind"] == "explicit":
                    continue
                need(case["kind"] == "stream")
                for v in doc["rows"]:
                    key = v["n"], v["leg"], v["sector"]
                    need(key not in src and v["leg"] == case["leg"])
                    need(v["library"] == doc["meta"]["orbit.so"])
                    src[key] = v
            need(set(src) == {(n, l, s) for n in ns for l in (0, 1)
                              for s in KEYS})
            for row in rows:
                n = row["n"]
                need(type(n) is int and n == len(seen) + 3)
                seen.append(n)
                need([r["leg"] for r in row["runs"]] == [0, 1])
                for l, run in enumerate(row["runs"]):
                    yield n, l, run["studies"], {s: src[n, l, s] for s in KEYS}
        need(seen == list(range(3, 13)))
        need(used == {p for p in hashes if p.startswith("raw/")})


def matrices(v, m):
    out = []
    for key in "GB":
        a = combine(v[key], v["tail"][key], (m, m))
        x = dbl(a)
        need(abs(x-x.T).max() <= 1e-9 * max(1., abs(x).max()))
        out.append((a+a.T)/2)
    return out


def diagnostics(C, g, b, Y, A, offset, new):
    k = C.shape[1]
    need(abs(dbl(C.T@g@C)-np.eye(k)).max() <= T)
    coef = solve(A, dbl(Y.T@g@C), assume_a="pos")
    P = Y @ dec(coef)
    R = C-P
    L = R.T@g@R
    Q = P.T@g@P
    H = P.T@b@P
    need(abs(dbl(Q+L)-np.eye(k)).max() <= T)
    mass = float(eigvalsh(dbl(Q))[0])
    need(mass > 1e-9)
    x = H[0, 0]/Q[0, 0]
    if k == 2:
        # Decimal Gram-Schmidt on the two projected columns.
        r = Q[0, 1]/Q[0, 0]
        q = Q[1, 1]-r*Q[0, 1]
        need(q > 0)
        y = (H[1, 1]-2*r*H[0, 1]+r*r*H[0, 0])/q
        z = (H[0, 1]-r*H[0, 0])**2/(Q[0, 0]*q)
        x = (x+y+((x-y)**2+4*z).sqrt())/2
    upper = float(x+offset)
    return (float(L[-1, -1]), float(np.trace(L)), mass,
            upper, upper-new)


def bounds(values, k, new):
    loss, trace, mass, upper, margin = values
    need(all(map(math.isfinite, values)))
    need(-1e-8 <= loss <= 1+T and loss <= trace+T and trace <= k+T)
    need(1e-9 < mass <= 1+T)
    need(max(loss, trace/k)-2*T <= 1-mass <= trace+2*T)
    need(new <= upper+T and margin >= -T)
    need(abs(upper-new-margin) <= 2*T)


def channel(n, s, cut, steps, mats):
    w = (n-1)//2 if s == "S" else 1
    want = 2 if s == "S" else 1
    offset = 2*n-1
    prev = []
    need(len(steps) == 8)
    for d, st in enumerate(steps, 1):
        m = d*w
        need(st["depth"] == d and st["cut"] == cut)
        g, b = (x[:m, :m] for x in mats)
        lam, U = eigh(dbl(g), driver="evd")
        saved = dbl(st["metric"])
        need(saved.shape == (m,) and np.all(np.diff(saved) >= 0))
        need(lam[-1] > 0 and lam[0] >= -1e-10*max(1., lam[-1]))
        need(abs(lam-saved).max() <= 64*m*np.finfo(float).eps*lam[-1])
        keep = lam > cut*lam[-1]
        need(np.array_equal(keep, saved > cut*saved[-1]))
        rank = int(keep.sum())
        roots = st["roots"]
        need(type(st["rank"]) is int and rank == st["rank"] > 0)
        need(len(roots) == min(want, rank))
        # Scaling preserves the retained span and conditions its metric.
        Y = dec(U[:, keep]/np.sqrt(lam[keep]))
        A = dbl(Y.T@g@Y)
        theta = eigvalsh(dbl(Y.T@b@Y), A, driver="gv")
        E = [r["energy"] for r in roots]
        need(all(type(e) is float for e in E) and E == sorted(E))
        need(abs(theta[:len(E)]+offset-E).max() <= T)
        V = np.column_stack([combine(r["coefficients"], r["low"], (m,))
                             for r in roots])
        need(abs(dbl(V.T@g@V)-np.eye(len(E))).max() <= T)
        need(abs(dbl(V.T@b@V)-np.diag(np.array(E)-offset)).max() <= T)
        for r in roots:
            e = pair(*r["shift"])
            need(abs(float(e+offset)-r["energy"]) <=
                 1e-14*max(1., abs(r["energy"])))
        tags = [f for f in st["flags"] if f.startswith("NONNESTED")]
        expected = []
        for i, (a, x) in enumerate(zip(prev, E)):
            if x > a+T:
                expected.append("NONNESTED_"+str(i))
        need(tags == expected)
        if d > 1:
            C = np.pad(oldV, ((0, w), (0, 0)), constant_values=D(0))
            for i in range(want):
                a, x = (prev+[None])[i], (E+[None])[i]
                vals = None
                if a is not None and x is not None:
                    vals = diagnostics(C[:, :i+1], g, b, Y, A, offset, x)
                    bounds(vals, i+1, x)
                yield oldrank, rank, a, x, vals
        prev, oldV, oldrank = E, V, rank


def audit(data, table):
    need(type(data) is bytes and type(table) is bytes)
    need(table.startswith((HEAD+"\n").encode()) and table.endswith(b"\n"))
    need(b"\r" not in table and table.count(b"\n") == 1681)
    reader = csv.reader(io.StringIO(table.decode("ascii")), strict=True)
    need(next(reader) == HEAD.split(","))
    count = paired = flagged = 0
    for n, leg, studies, src in records(data):
        mats = {s: matrices(src[s], 8*((n-1)//2 if s == "S" else 1))
                for s in KEYS}
        for cut, trial in zip(CUTS, studies, strict=True):
            ch = trial["channels"]
            need(trial["cut"] == cut and set(ch) == set(KEYS))
            streams = {s: channel(n, s, cut, ch[s], mats[s]) for s in KEYS}
            for d in range(2, 9):
                for s, i in zip("SSJT", (0, 1, 0, 0)):
                    r, t, a, x, vals = next(streams[s])
                    row = next(reader)
                    need(len(row) == 17 and number(row[2]) == cut)
                    need(row[:2] == [str(n), str(leg)])
                    need(row[3:8] == list(map(str, (d, s, i, r, t))))
                    for cell, e in zip(row[8:10], (a, x)):
                        need(cell == "" if e is None else number(cell) == e)
                    count += 1
                    if vals is None:
                        need(row[10:] == ["", "0", "", "", "", "", ""])
                        continue
                    rise = x-a
                    flag = int(x > a+T)
                    need(number(row[10]) == rise and row[11] == str(flag))
                    got = tuple(map(number, row[12:]))
                    bounds(got, i+1, x)
                    for p, q, tol in zip(got, vals, (1e-8, 1e-8, T, T, T)):
                        need(abs(p-q) <= tol)
                    paired += 1
                    flagged += flag
    need(count == 1680 and next(reader, None) is None)
    return dict(rows=count, paired=paired, flagged=flagged,
                missing=count-paired)


def verify(data, table):
    with localcontext(Context(prec=72)), warnings.catch_warnings():
        warnings.simplefilter("error")
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            return audit(data, table)
