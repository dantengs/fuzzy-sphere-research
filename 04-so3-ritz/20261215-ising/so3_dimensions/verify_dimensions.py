"""Reconstruct the preregistered calibration from rational characteristic polynomials."""
import csv
import io
import re
from codecs import BOM_UTF8
from decimal import Context, Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
from math import comb


def _rational(value):
    """Decimal-to-int conversion avoids the decimal string length cutoff."""
    if not isinstance(value,str) or not re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?",value):
        raise ValueError("fraction encoding")
    top,sep,bottom = value.partition("/")
    a,b = int(Decimal(top)), int(Decimal(bottom)) if sep else 1
    q = Fraction(a,b)
    if q.denominator!=b or (sep and b==1) or top=="-0":
        raise ValueError("noncanonical fraction")
    return q


def check_dimensions(documents, csv_bytes):
    """Check the exact campaign layout. Caller must authenticate inputs separately."""
    stages = (list(range(2, 5)), list(range(5, 14)), [14, 15, 16, 17, 20, 24, 32])
    return _check(documents, csv_bytes, stages)


def check_norms(documents):
    """Reject rescaled or null seeds in real data, independently of fitted roots."""
    for doc in documents:
        for p in doc["points"]:
            n = p["n"]
            m = p["moments"]
            z = Fraction(6, (n+2)*(n+3))
            j = z * n*n*(n-1)/15
            weights = [comb(n-1,i) for i in range(n)]
            kernel = [Fraction(3*(i-n+1)**2,n*(n-1))-1 for i in range(2*n-1)]
            ratio = [q/comb(2*n-2,k) for k,q in enumerate(kernel)]
            tr = [w*sum(v*ratio[i+k] for k,v in enumerate(weights))
                  for i,w in enumerate(weights)]
            t = Fraction(6,n*(n+1)) * (sum(q*q for q in kernel)
                                       - Fraction(4,n+2)*sum(q*q for q in tr))
            if t <= 0 or any(_rational(m[c][0])!=norm for c,norm in
                             (("vac",z),("J",j),("T",t))):
                raise ValueError("Seed normalization failed")
    return True


def check_fresh(document, csv_bytes, sizes):
    """Check a standalone user-selected size list, without campaign attestation."""
    if not sizes or len(set(sizes))!=len(sizes) or any(type(n) is not int or n<2 for n in sizes):
        raise ValueError("Size list")
    check_norms([document])
    return _check([document],csv_bytes,(list(sizes),))


def _check(documents, csv_bytes, stages):
    """Recompute every ratio directly from rational moments."""
    header = (
        "N,S2,J2,T1,J1,DeltaS_J2,DeltaS_T1,DeltaS_J1,"
        "scale_T1_over_J2,scale_T1_over_J1,status_J2,status_T1,status_J1"
    )
    number = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")

    def require(condition):
        if not condition:
            raise ValueError

    def dec(q):
        return Decimal(q.numerator) / Decimal(q.denominator)

    def levels(row, u, two=True):
        require(type(row) is list and len(row) == (5 if two else 2))
        m = list(map(_rational, row))
        a, b = m[:2]
        require(a >= 0 and a + b >= 0 and (a > 0 or not any(m)))
        one = u * (a + b) / a if a else None
        if not two:
            return one, None

        c, k, d = m[2:]
        det = a * c - b * b
        require(k == c and c >= 0 and det >= 0)
        require(det > 0 or a * d == b * c)
        require(c + d >= 0 and (a + b) * (c + d) >= (b + c) ** 2)
        if (10**9 + 1) ** 2 * b * b >= (10**9 - 1) ** 2 * a * c:
            return one, None

        # Characteristic polynomial of the generalized C pencil.
        trace = (a * d - b * c) / det
        product = (b * d - c * c) / det
        radius2 = u * u * (trace * trace / 4 - product)
        require(radius2 > 0)
        return one, (u * (1 + trace / 2), radius2)

    def lower_gap(source, vacuum):
        if source is None or vacuum is None:
            return None
        a = source[0] - vacuum[0]
        b, c = vacuum[1], source[1]
        # Rationalize both possible cancellations in a + sqrt(b) - sqrt(c).
        z = dec(b - c) / (dec(b).sqrt() + dec(c).sqrt())
        if a * (b - c) >= 0:
            return dec(a) + z
        p, q = a * a - b - c, 4 * b * c
        r = dec(q).sqrt()
        numerator = dec(p) + r if p >= 0 else dec(q - p * p) / (r - dec(p))
        return numerator / (dec(a) - z)

    def verify_row(point, n, row):
        require(type(point["n"]) is int and point["n"] == n)
        require(len(row) == 13 and row[0] == str(n))
        m, u = point["moments"], 2 * n - 1
        v1, v2 = levels(m["vac"], u)
        j1, j2 = levels(m["J"], u)
        t1, _ = levels(m["T"], u, False)

        s = dec(4 * v2[1]).sqrt() if v2 is not None else None
        j2 = lower_gap(j2, v2)
        t1 = dec(t1 - v1) if t1 is not None and v1 is not None else None
        j1 = dec(j1 - v1) if j1 is not None and v1 is not None else None

        expected = [s, j2, t1, j1]
        statuses = []
        for gap, factor in ((j2, 2), (t1, 3), (j1, 2)):
            status = (
                "MISSING_S" if s is None else
                "MISSING_SCALE" if gap is None else
                "NONPOSITIVE_SCALE" if gap <= 0 else
                "CONDITIONAL"
            )
            statuses.append(status)
            expected.append(factor * s / gap if status == "CONDITIONAL" else None)

        for gap in (j2, j1):
            valid = t1 is not None and t1 > 0 and gap is not None and gap > 0
            expected.append(2 * t1 / (3 * gap) if valid else None)

        require(row[10:] == statuses)
        for i, (field, ref) in enumerate(zip(row[1:10], expected)):
            if ref is None:
                require(field == "")
                continue
            require(number.fullmatch(field))
            value = Decimal(field)
            require(value.is_finite() and ref.is_finite())
            if i < 4:
                require(value.compare(0) == ref.compare(0))
            require(abs(value - ref) <= Decimal("1e-40") * max(1, abs(ref)))

    try:
        require(type(documents) is list and len(documents) == len(stages))
        require(type(csv_bytes) is bytes and csv_bytes.startswith(BOM_UTF8))
        stream = io.StringIO(csv_bytes.decode("utf-8-sig"), newline=None)
        require(stream.readline().rstrip("\n") == header)
        rows = csv.reader(stream, strict=True)

        with localcontext(Context(prec=80, rounding=ROUND_HALF_EVEN)):
            for doc, sizes in zip(documents, stages):
                require(doc["schema"] == "so3-ritz/1" and doc["version"] == "1.0.0")
                require(doc["scalar_only"] is False)
                require(doc["rank_cut"] == "1/1000000000")
                require(doc["model"] == {
                    "g": 1, "V0": 1, "filling": "half", "orbitals": sizes
                })
                points = doc["points"]
                require(type(points) is list and len(points) == len(sizes))
                for point, n in zip(points, sizes):
                    verify_row(point, n, next(rows))
            require(next(rows, None) is None)
        return True
    except Exception:
        pass
    raise ValueError("Dimension verification failed") from None
