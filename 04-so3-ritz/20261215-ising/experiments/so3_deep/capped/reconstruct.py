"""Independent verification of capped Ritz studies from supplied moments only.

Originally written by an isolated reviewer before execution. The dispatcher
added serialization replay of the high/low fields and H positivity.
The caller is responsible for authenticating source and input provenance.
"""
import math

import numpy as np
from scipy import linalg as la


def inspect_study(raw, studies):
    """Raise ArithmeticError on disagreement and return verification counts."""
    real = np.longdouble
    eps = np.finfo(float).eps
    ext = np.finfo(real).eps
    sectors = ("S", "J", "T")
    cuts = (1.e-8, 1.e-7, 1.e-9)
    totals = dict(matrices=0, joint=0, steps=0, roots=0, estimates=0, ratios=0)

    def need(ok):
        if not ok:
            raise ArithmeticError("independent capped reconstruction")

    def fields(obj, names):
        need(type(obj) is dict and set(obj) == set(names.split()))

    def sequence(obj, size):
        need(type(obj) is list and len(obj) == size)
        return obj

    def number(x):
        need(type(x) in (float, int) and math.isfinite(x))
        return float(x)

    def array(obj, shape):
        a = np.asarray(sequence(obj, shape[0]), dtype=object)
        need(a.shape == shape and all(type(x) in (float, int) for x in a.flat))
        a = a.astype(real)
        need(np.isfinite(a).all())
        return a

    def exact(x, expected):
        if expected is None:
            need(x is None)
        else:
            need(number(x) == expected)

    def peak(x):
        return np.max(np.abs(x))

    def norm(x):
        return np.sqrt(x @ x)

    def symmetric(x):
        need(peak(x - x.T) <= 1.e-9 * max(1., peak(x)))
        return (x + x.T) / 2

    def psd(x):
        a = symmetric(x)
        low = la.eigvalsh(np.asarray(a, float), lower=False, driver="ev")[0]
        need(low >= -1.e-9 * max(1., peak(a)))

    need(np.finfo(real).nmant >= 63)
    sequence(raw, 3)
    n = raw[0]["n"]
    need(type(n) is int and 3 <= n <= 16)
    data = {}
    for doc in raw:
        fields(doc, "n sector leg counts library lengths G B K tail")
        fields(doc["tail"], "lengths G B K")
        key = doc["sector"]
        need(key in sectors and key not in data)
        need(type(doc["n"]) is int and doc["n"] == n)
        need(type(doc["leg"]) is int and doc["leg"] in (0, 1))
        need(doc["leg"] == raw[0]["leg"] and doc["library"] == raw[0]["library"])
        counts = sequence(doc["counts"], 6)
        need(all(type(x) is int and x > 0 for x in counts))
        need(counts[3] == np.finfo(real).nmant + 1 >= 64 and counts[4] >= counts[0])
        width = (n - 1) // 2 if key == "S" else 1
        size = 8 * width
        decoded = []
        for name in ("lengths", "G", "B", "K"):
            shape = (size,) if name == "lengths" else (size, size)
            hi = array(doc[name], shape)
            lo = array(doc["tail"][name], shape)
            need(np.all(abs(lo) <= 1.e-15 * np.maximum(1., abs(hi))))
            need(np.array_equal((hi + lo).astype(float), hi))
            need(np.array_equal((hi + lo) - hi, lo))
            decoded.append(hi + lo)
        lengths, g, b, k = decoded
        lengths = lengths.reshape(8, width)
        stopped = lengths <= 1.e-9
        need(np.all(lengths >= 0) and not stopped[0].any())
        need(np.all(lengths[1:][stopped[:-1]] == 0))
        dead = stopped.ravel()
        for matrix in (g, b, k):
            need(not matrix[dead, :].any() and not matrix[:, dead].any())
            symmetric(matrix)
            totals["matrices"] += 1
        psd(k)
        psd(b + (2 * n - 1) * g)
        psd(np.block([[g, b], [b.T, k]]))
        totals["joint"] += 1
        data[key] = width, g, b, k

    for trial, cut in zip(sequence(studies, 3), cuts):
        fields(trial, "cut channels estimates")
        exact(trial["cut"], cut)
        channels = trial["channels"]
        fields(channels, "S J T")
        energies = {key: [] for key in sectors}
        flags_by_depth = [[] for _ in range(8)]

        for key in sectors:
            width, G, B, K = data[key]
            wanted = 2 if key == "S" else 1
            previous = []
            for depth, step in enumerate(sequence(channels[key], 8), 1):
                fields(step, "depth rank cut metric roots flags")
                need(type(step["depth"]) is int and step["depth"] == depth)
                exact(step["cut"], cut)
                m = depth * width
                g, b, k = (symmetric(x[:m, :m]) for x in (G, B, K))
                gd = np.asarray(g, float)

                # Preserve the specified binary64 metric projector. Independently
                # check its spectrum using upper-triangle QR diagonalization.
                lam, vectors = np.linalg.eigh(gd)
                independent = la.eigvalsh(gd, lower=False, driver="ev")
                reported = array(step["metric"], (m,))
                need(lam[-1] > 0 and lam[0] > -1.e-10 * max(1., lam[-1]))
                mtol = 64 * m * eps * lam[-1]
                need(peak(independent - lam) <= mtol)
                need(peak(reported - lam) <= mtol and np.all(np.diff(reported) >= 0))
                bound = cut * lam[-1]
                keep = lam > bound
                rank = int(np.count_nonzero(keep))
                need(type(step["rank"]) is int and step["rank"] == rank)
                rd = np.asarray(reported, float)
                need(np.array_equal(rd > cut * rd[-1], keep))
                flags = []
                if np.min(abs(lam - bound)) <= .01 * bound:
                    flags.append("METRIC_EDGE")
                if rank < wanted:
                    flags.append("MISSING")

                # Solve the unwhitened retained pencil directly. Its generalized
                # eigenvectors provide a G-orthonormal frame for the defect.
                q = vectors[:, keep].astype(real)
                a = q.T @ g @ q
                h = q.T @ b @ q
                theta, rotation = la.eigh(
                    np.asarray((h + h.T) / 2, float),
                    np.asarray((a + a.T) / 2, float), driver="gv", lower=False)
                frame = q @ rotation.astype(real)
                need(peak(frame.T @ g @ frame - np.eye(rank)) <= 2.e-7)

                # Account for binary64 metric eigenvectors and extended-precision
                # contractions. Cap disagreement even at the smallest retained rank.
                cond = lam[-1] / lam[keep][0]
                noise = 2.e-11 + 64 * (eps * math.sqrt(cond) + ext * cond)
                escale = max(1., peak(theta))
                roots = sequence(step["roots"], min(wanted, rank))
                current, columns = [], []
                for j, root in enumerate(roots):
                    fields(root, "energy width_sq width galerkin coefficients low shift width_sq_tail mantissa")
                    need(type(root["mantissa"]) is int and root["mantissa"] == np.finfo(real).nmant)
                    top = array(root["coefficients"], (m,))
                    low = array(root["low"], (m,))
                    c = top + low
                    need(np.array_equal(c.astype(float), top) and np.array_equal(c - top, low))
                    need(norm(c) > 0 and norm(c - q @ (q.T @ c)) <= 2.e-8 * norm(c))
                    gc, bc, kc = g @ c, b @ c, k @ c
                    mass = c @ gc
                    need(abs(mass - 1) <= min(1.e-7, 4 * noise))
                    need(all(abs(old @ gc) <= min(1.e-7, 4 * noise) for old in columns))
                    columns.append(c)
                    energy = number(root["energy"])
                    high, rest = array(root["shift"], (2,))
                    e = high + rest
                    need(float(e) == high and e - high == rest)
                    need(energy == float(e + (2 * n - 1)))
                    need(e == (c @ b) @ c)
                    etol = min(1.e-7 * max(1., abs(e)), 4 * noise * escale)
                    need(abs(e - theta[j]) <= etol)
                    need(abs(e - (c @ bc) / mass) <= etol)
                    # Invariant under signs and rotations of degenerate roots.
                    overlap = frame.T @ gc
                    need(abs(overlap @ overlap - 1) <= 2.e-7)
                    need(norm((theta - theta[j]) * overlap) <= 5.e-7 * escale)
                    defect = norm(frame.T @ (bc - e * gc))
                    gal = number(root["galerkin"])
                    need(gal >= 0 and abs(gal - defect) <= min(5.e-8, 4 * noise * escale))
                    need((gal > 1.e-7) == (defect > 1.e-7))
                    if gal > 1.e-7:
                        flags.append("GALERKIN_" + str(j))

                    # Evaluate the signed full-space quadratic form independently.
                    variance = c @ ((kc - e * bc) - e * (bc - e * gc))
                    signed = number(root["width_sq"])
                    recorded = real(signed) + real(number(root["width_sq_tail"]))
                    need(float(recorded) == signed and recorded - signed == root["width_sq_tail"])
                    # Bit-level transcription of the reported finite precision contraction,
                    # separate from the different grouping of the variance above.
                    need(recorded == c @ kc - 2 * e * (c @ bc) + e * e * (c @ gc))
                    scale = max(1., abs(c @ kc), abs(e * (c @ bc)), abs(e * e * mass))
                    vtol = min(5.e-8 * max(1., abs(variance)), 8 * noise * scale)
                    need(abs(signed - variance) <= vtol)
                    # Require exact sign-dependent reporting of the stored value.
                    if signed < 0:
                        exact(root["width"], None)
                        tag = "NEGATIVE_K_" if signed < -1.e-7 else "ROUNDING_K_"
                        flags.append(tag + str(j))
                    else:
                        exact(root["width"], math.sqrt(signed))
                    if j < len(previous) and energy > previous[j] + 1.e-7:
                        flags.append("NONNESTED_" + str(j))
                    current.append(energy)
                    totals["roots"] += 1
                need(step["flags"] == flags)
                flags_by_depth[depth - 1].extend(key + "_" + f for f in flags)
                energies[key].append(current)
                previous = current
                totals["steps"] += 1

        for i, row in enumerate(sequence(trial["estimates"], 8)):
            fields(row, "n depth cut vacuum s j t DeltaS_J DeltaS_T ratio flags")
            need(type(row["n"]) is int and row["n"] == n)
            need(type(row["depth"]) is int and row["depth"] == i + 1)
            exact(row["cut"], cut)
            scalar = energies["S"][i]
            vacuum = scalar[0]
            s = scalar[1] - vacuum if len(scalar) == 2 else None
            j = energies["J"][i][0] - vacuum
            t = energies["T"][i][0] - vacuum
            valid = s is not None and s > 0
            flags = flags_by_depth[i]
            if not valid:
                flags.append("S_GAP")
            if j <= 0:
                flags.append("J_SCALE")
            if t <= 0:
                flags.append("T_SCALE")
            expected = dict(vacuum=vacuum, s=s, j=j, t=t,
                            DeltaS_J=2 * s / j if valid and j > 0 else None,
                            DeltaS_T=3 * s / t if valid and t > 0 else None,
                            ratio=2 * t / (3 * j) if j > 0 and t > 0 else None)
            for name, value in expected.items():
                exact(row[name], value)
            need(row["flags"] == flags)
            totals["estimates"] += 1
            totals["ratios"] += 3
    return totals


def inspect_sensitivity(runs, reported):
    """Rebuild cross-leg changes from flattened observables before sealing."""
    def features(study, d):
        ranks = {}
        values = {}
        for channel in ("S", "J", "T"):
            row = study["channels"][channel][d]
            ranks[channel + "_RANK"] = row["rank"]
            for index, record in enumerate(row["roots"]):
                for key in ("energy", "width_sq"):
                    values[channel + str(index) + "_" + key] = record[key]
        for name in ("DeltaS_J", "DeltaS_T", "ratio"):
            values[name] = study["estimates"][d][name]
        return ranks, values

    if len(reported) != 8 or [trial["leg"] for trial in runs] != [0, 1]:
        raise ArithmeticError("leg coverage")
    for d, flags in enumerate(reported):
        ranks, values = features(runs[0]["studies"][0], d)
        changes = set()
        for leg in runs:
            for index, case in enumerate(leg["studies"]):
                alt, other = features(case, d)
                prefix = f"leg{leg['leg']}_cut{index}_"
                changes.update(prefix + k for k in ranks if ranks[k] != alt[k])
                # Different numbers of available roots are encoded by the ranks.
                for name in values.keys() & other.keys():
                    x, y = values[name], other[name]
                    if x is None or y is None:
                        different = x is not y
                    else:
                        different = abs(x-y) >= max(1., abs(x), abs(y)) * 1.e-6
                    if different:
                        changes.add(prefix + name)
        if sorted(flags) != sorted(changes):
            raise ArithmeticError("sensitivity mismatch")
