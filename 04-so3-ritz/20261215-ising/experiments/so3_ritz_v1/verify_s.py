"""Independent verifier for the SO(3) Ritz v1 scalar publication."""
from decimal import Context, Decimal as D, ROUND_HALF_EVEN, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
import json
from math import comb, log2
from pathlib import Path
import re

from matplotlib import __version__ as mpl_version
from PIL import Image


HERE = Path(__file__).resolve().parent
CASES = (
    ("small3", "small_check3", "rsmfast"),
    ("grid1", "grid_check1", "rgrfast"),
    ("span1", "span_check1", "rspfast"),
)
FILES = ("plan.md", "plan.json", "proof.py", "campaign.py",
         "publication.md", "publish_s.py", "render_s.py", "verify_s.py")
HEADER = ("N,rank,status,E_minus,E_plus,S2,twice_sigma,S2_over_2sqrt2N,"
          "variance_H_exact,gap_squared_exact,center_H_exact")


def need(condition):
    if not condition:
        raise ValueError("scalar publication verification failed")


def digest(b):
    return sha256(b).hexdigest()


def encoded(obj):
    return (json.dumps(obj, sort_keys=True, indent=2,
                       allow_nan=False) + "\n").encode("ascii")


def dec(q):
    return D(q.numerator) / D(q.denominator)


def cubic(n, u):
    # Integrate the coherent-orbital cubic kernel from DERIVATION.md.
    # The ratio of the two beta integrals at power j is (j+2)/(n-1).
    L = n - 1
    a, b = Q(1, n), Q(1, u)
    tau = Q(sum(comb(L + j, j)**2 for j in range(n)),
            (u * comb(2 * L, L))**2)
    p = (6*a*b - 8*tau + 2*b*b,
         4*a*b - 4*a*a - b, 2*a - b)
    q = (2*b + 2*a*a - 8*a*b + 2*b*b + 2*tau,
         -4*(a - 2*a*a + a*b), 1 - 2*a + b)
    return sum(Q(6, (n+j+1)*comb(n+j, j+1)) *
               (p[j] - Q(j+2, n-1)*q[j]) for j in range(3))


def point(n, raw):
    u = 2*n - 1
    a, b, c, cc, d = map(Q, raw["moments"]["vac"])
    det = a*c - b*b
    var = Q(u*(n-1)*(n-2)*(n+2)*(n+3), (n*(n+1))**2)
    need(a == Q(6, (n+2)*(n+3)) and (n+1)*b == -2*a)
    need(c == cc and c >= 0 and u*u*det == a*a*var)
    need(d == cubic(n, u))

    scale = 10**9
    rank = 0 if c == 0 else 1 + int(
        (scale+1)**2*b*b < (scale-1)**2*a*c)

    # det(E G - H_projected) = det E² - t E + k.
    x, y, z = u*(a+b), u*(b+c), u*(c+d)
    t, k = a*z + c*x - 2*b*y, x*z - y*y
    pair = []
    gap = square = center = None

    with localcontext(Context(prec=90, rounding=ROUND_HALF_EVEN)):
        if rank == 2:
            need(det > 0)
            mid = t / (2*det)
            g2 = (t*t - 4*det*k) / det**2
            need(g2 > 0 and g2 >= 4*var)
            center, square = str(mid), str(g2)
            gap = str(dec(g2).sqrt())

            # Obtain the other root from the exact product to avoid
            # subtracting nearly equal rounded quantities.
            large = dec(abs(mid)) + dec(g2/4).sqrt()
            if mid < 0:
                large = -large
            other = dec(k/det)/large if mid else -large
            lo, hi = sorted((large, other))
            need(lo < hi)
            pair = [str(v) if v else "0" for v in (lo, hi)]

        expected = dict(
            n=n,
            moments={"vac": list(map(str, (a, b, c, cc, d)))},
            ranks={"vac1": 1, "vac2": rank},
            roots={"vac1": [str(dec(x/a))], "vac2": pair},
            offsets={"S2": gap},
            scalar={"variance_H": str(var), "gap_squared": square,
                    "center_H": center},
        )
        need(encoded(raw) == encoded(expected))

    with localcontext(Context(prec=80, rounding=ROUND_HALF_EVEN)):
        lower = str(2*dec(var).sqrt())
        ratio = str(D(gap)/(2*D(2*n).sqrt())) if pair else ""

    lo, hi = raw["roots"]["vac2"] or ("", "")
    return [str(n), str(rank), "TRIAL" if pair else "MISSING",
            lo, hi, gap or "", lower, ratio, str(var),
            square or "", center or ""]


def tables(payload, rows):
    # All fields are canonical numeric strings or fixed status labels.
    csv = HEADER + "\n" + "".join(",".join(r) + "\n" for r in rows)
    need(payload["scalar.csv"] == csv.encode("utf-8-sig"))

    lines = payload["report.md"].decode("utf-8").splitlines()

    def fmt(s):
        return format(D(s), ".9f") if s else "缺根"

    with localcontext(Context(prec=80, rounding=ROUND_HALF_EVEN)):
        expected = [
            "| N | 秩 | E₋ | E₊ | S₂ | 2σ | S₂ / [2√(2N)] |",
            "|---:"*7 + "|",
        ]
        for r in rows:
            cells = r[:2] + [fmt(v) for v in r[3:8]]
            expected.append("| " + " | ".join(cells) + " |")
        need([s for s in lines if "|" in s] == expected)

        selected, = [r for r in rows if r[0] == "12"]
        if selected[5]:
            lead = (f"N = 12 的两列标量根间距为 **{fmt(selected[5])} V₀**。"
                    f"同一试探真空给出的下界为 **{fmt(selected[6])} V₀**。")
        else:
            lead = "N = 12 缺少可报告的两列标量根。"
        need([s for s in lines if "**" in s or s.startswith("N = ")]
             == [lead])


def figures(payload, rows):
    png = payload["scalar.png"]
    with Image.open(BytesIO(png)) as im:
        need(im.format == "PNG" and im.size == (2200, 1000))
        im.verify()
    with Image.open(BytesIO(png)) as im:
        rgb = im.convert("RGB")
    pixels = rgb.load()

    def hit(x, y, color, radius=2):
        i, j = round(x), round(y)
        return any(pixels[a, b] == color
                   for a in range(i-radius, i+radius+1)
                   for b in range(j-radius, j+radius+1))

    small = [r for r in rows if int(r[0]) <= 17]
    left = max([1.] + [float(r[j]) for r in small
                       for j in (5, 6) if r[j] not in ("", None)])
    right = max([1.] + [float(r[7]) for r in rows if r[7] not in ("", None)])
    width = (.975 - .078)/2.28

    for data, col in ((small, 5), (small, 6), (rows, 7)):
        panel = int(col == 7)
        for r in data:
            n = int(r[0])
            fx = (log2(n/1.68)/log2(1225/1.68) if panel
                  else (n-1.35)/(17.65-1.35))
            if r[col] in ("", None):
                fy = .035
            elif panel:
                fy = float(r[col])/(1.1*right)
            else:
                fy = (float(r[col])/left + .125)/1.225

            x = 2200*(.078 + width*(1.28*panel + fx))
            y = 1000*(1 - .205 - (.73-.205)*fy)
            if r[col] in ("", None):
                need(all(hit(x+i, y+j, (23, 46, 67))
                         for i in (-5, 5) for j in (-5, 5)))
            elif col == 6:
                need(all(hit(x+i, y, (164, 67, 30))
                         for i in (-11.5, 11.5)))
            elif panel:
                need(all(hit(x, y+j, (0, 104, 159), 2) for j in (-4, 4)))
            else:
                need(all(hit(x+i, y, (0, 104, 159), 3)
                         for i in (-4, 4)))

    pdf = payload["scalar.pdf"]
    need(pdf.startswith(b"%PDF-"))
    need(len(re.findall(rb"/Type\s*/Page\b", pdf)) == 1)
    box, = re.findall(rb"/MediaBox\s*\[([^]]+)\]", pdf)
    need(list(map(D, box.decode("ascii").split()))
         == [0, 0, 792, D("360")])
    end = re.search(rb"startxref\s+(\d+)\s+%%EOF\s*\Z", pdf)
    need(end is not None and pdf[int(end[1]):].startswith(b"xref"))


def check(payload):
    need(type(payload) is dict and
         all(type(v) is bytes for v in payload.values()))
    names = {"report.md", "scalar.csv", "scalar.png", "scalar.pdf"}
    names.update(f"raw/{key}.json" for _, _, key in CASES)
    need(set(payload) == names | {"sources.json"})

    manifest = json.loads(payload["sources.json"])
    need(re.fullmatch(r"[0-9a-f]{40}", manifest["commit"]))
    docs = {name: digest((HERE/name).read_bytes()) for name in FILES}
    plan = json.loads((HERE/"plan.json").read_bytes())
    need(plan["schema"] == "so3-ritz-plan/1")
    stages = plan["stages"]
    locks, inputs, rows = {}, {}, []

    for primary, stage, key in CASES:
        need(stages[stage]["source"] == primary)
        job = stages[primary]["jobs"][key]
        need(job["entry"] == "produce_v1")
        sizes = job["cases"]["sizes"]
        need(job["cases"] == {"sizes": sizes, "scalar_only": True})
        audit, = stages[stage]["jobs"].values()
        need(audit["cases"]["inputs"][key] == job["cases"])
        need(audit["cases"]["sizes"] == sizes)

        # Publication-time authenticated metadata only.
        proof_bytes = (HERE/"proofs"/f"{stage}.json").read_bytes()
        record_bytes = (HERE/"records"/f"{primary}.json").read_bytes()
        proof = json.loads(proof_bytes)
        record = json.loads(record_bytes)
        need(proof["verified"] is True and proof["stage"] == stage)
        need(record["stage"] == primary)
        need(proof["records"][primary] == digest(record_bytes))
        locks[stage] = digest(proof_bytes)
        for name in ("plan.md", "plan.json", "proof.py", "campaign.py"):
            need(proof["sources"]["experiments/so3_ritz_v1/" + name]
                 == docs[name])

        raw = payload[f"raw/{key}.json"]
        need(digest(raw) == proof["jobs"][key]["sha256"])
        inputs[key] = dict(sha256=digest(raw),
                           job=record["jobs"][key]["id"])

        points = json.loads(raw)["points"]
        need(type(points) is list)
        doc = {
            "schema": "so3-ritz/1", "version": "1.0.0",
            "model": {"g": 1, "V0": 1, "filling": "half",
                      "orbitals": sizes},
            "scalar_only": True, "rank_cut": "1/1000000000",
            "points": points,
        }
        need(encoded(doc) == raw)
        rows.extend(point(n, p) for n, p in zip(sizes, points, strict=True))

    need([int(r[0]) for r in rows] ==
         [*range(2, 33), 48, 64, 96, 128, 256, 512, 1024])

    expected = dict(
        files=docs, proofs=locks, inputs=inputs,
        commit=manifest["commit"], version="1.0.0",
        plot=dict(matplotlib=mpl_version, pixels=[2200, 1000],
                  x_scale=["linear", "log2"], first_panel_max_n=17),
        output={name: digest(payload[name]) for name in names},
    )
    need(encoded(expected) == payload["sources.json"])
    tables(payload, rows)
    figures(payload, rows)
    return True
