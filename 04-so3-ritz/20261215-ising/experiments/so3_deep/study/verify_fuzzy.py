"""Independent read-only verification of fuzzy1. No local imports."""
import csv
import io
import json
import os
import re
import subprocess
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
PUB = ROOT / "scratch/so3_diagnosis/public-v1/data.git"
REV = "23c48b178b922accdf74025448b09fde3d67c31f"
STUDY = "experiments/so3_deep/study/"
CAP = "experiments/so3_deep/capped/capped1.json"
OUT = "scratch/so3_diagnosis/fuzzy1/"
ZIP_SHA = "121ae366fe92c7bff293b5ff78cdc214b9b16c90f323cafdca4f929858a007aa"
SRC_SHA = "f1ab519f5fcdcc3e7377545ddd43497f72cae43781a12a8ea955b7ff216ce25c"
INPUTS = {
    "fuzzy_sphere/raw/scans/fixed_g_singlet_energies.csv":
        "11666b74c29290551a1c4eaa8b7ab752dc72d1f8a5285f4a7843141f4fb16117",
    "comparison/fixed_coupling_singlet.csv":
        "07b8ba89579f181c0de4abb70a995016717a7169905d4eeaa5f87e0934ceea2a",
    "comparison/singlet_tuned.csv":
        "485eee30df0784e1d4dc786e101a028d4a49bfc4e16c518be758455daa1d20e4",
}
NS = range(5, 13)
PANELS = {
    "a": {F(i, 10) for i in range(3, 21)},
    "b": {F(i, 10) for i in (3, 7, 10, 15, 30, 100)},
}
LIMIT = F("1e-7")
EPS = F("1e-38")


def need(ok):
    if not ok:
        raise ValueError


def digest(data):
    return sha256(data).hexdigest()


def git(*args, public=False):
    env = {k: v for k, v in os.environ.items()
           if not k.upper().startswith("GIT_")}
    env.update(GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0",
               GIT_ALLOW_PROTOCOL="", GIT_TERMINAL_PROMPT="0")
    if public:
        env["GIT_DIR"] = str(PUB)
    return subprocess.run(
        ["git", "--no-replace-objects", "-c", "protocol.allow=never", *args],
        cwd=ROOT, env=env, capture_output=True, check=True, timeout=30
    ).stdout


def read(name):
    p = ROOT / name
    need(p.resolve(strict=True) == p and p.is_file())
    return p.read_bytes()


def rows(data):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""),
                        strict=True)
    header = next(reader)
    need(header and all(header) and len(header) == len(set(header)))
    return [dict(zip(header, row, strict=True)) for row in reader]


def number(s):
    need(len(s) <= 256 and re.fullmatch(
        r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]{1,3})?", s))
    return F(s)


def index(data, key, keys):
    result = {key(r): r for r in data}
    need(len(result) == len(data) and set(result) == set(keys))
    return result


def near(x, y):
    need(abs(x - y) <= EPS * max(1, abs(y)))


def verify_row(row, expected):
    need(list(row) == list(expected))
    for k, v in expected.items():
        if not isinstance(v, F):
            need(row[k] == str(v))
            continue
        x = number(row[k])
        if k in ("g", "E0", "ES", "EJ", "shown_a", "shown_b",
                 "E0_ref", "ES_ref", "EJ_ref", "E0_var", "s_var", "j_var"):
            need(x == v)
        else:
            near(x, v)
        if k == "diff":
            need(x >= 0 and (x > LIMIT) == (v > LIMIT))
            need((x == 0) == (v == 0))


def spectrum(e0, es, ej):
    s, j = es - e0, ej - e0
    need(s > 0 and j > 0)
    return dict(E0=e0, ES=es, EJ=ej, s=s, j=j, delta=2*s/j)


def public_tables():
    need(PUB.resolve(strict=True) == PUB)
    need(git("rev-parse", "--is-bare-repository", public=True).strip() == b"true")
    need(git("rev-parse", "HEAD", public=True).strip() == REV.encode())

    def blob(name):
        return git("cat-file", "blob", REV + ":" + name, public=True)

    manifest = blob("SHA256SUMS").decode("utf-8-sig").splitlines()
    tables = []
    for name, h in INPUTS.items():
        lines = [s for s in manifest if s.endswith("  " + name)]
        need(lines == [h + "  " + name])
        data = blob(name)
        need(digest(data) == h)
        tables.append(rows(data))
    return tables


def capped(receipt):
    need(receipt == dict(schema="so3-publication-receipt/2", ticket="capped1",
                         archive="Capped-results.zip", count=58,
                         sha256=ZIP_SHA, sources=SRC_SHA))
    data = read("scratch/so3_capped/capped1/Capped-results.zip")
    need(digest(data) == ZIP_SHA)
    with ZipFile(io.BytesIO(data)) as z:
        names = z.namelist()
        need(len(names) == len(set(names)) == receipt["count"])
        src = z.read("sources.json")
        need(digest(src) == SRC_SHA)
        meta = json.loads(src)
        need(meta["schema"] == "so3-publication/2")
        need(names == sorted([*meta["files"], "sources.json"]))
        body = z.read("dimensions.csv")
        need(digest(body) == meta["files"]["dimensions.csv"])
    selected = [r for r in rows(body) if int(r["N"]) in NS
                and r["depth"] == "8" and number(r["cut"]) == F("1e-8")]
    return index(selected, lambda r: int(r["N"]), NS)


def audit(public, cap, outputs):
    raw, display, tuned = public
    need(tuple(map(len, public)) == (160, 192, 8))
    keys = [(n, g) for n in NS for g in sorted(PANELS["a"] | PANELS["b"])]
    raw = index(raw, lambda r: (int(r["N"]), number(r["g"])), keys)
    shown = index(display, lambda r: (r["panel"], int(r["N"]), number(r["g"])),
                  ((p, n, g) for p in PANELS for n in NS for g in PANELS[p]))
    tuned = index(tuned, lambda r: int(r["N"]), NS)
    fixed, adjusted, matched = [rows(outputs[k]) for k in
                                ("all-fixed.csv", "tuned.csv", "same-g.csv")]
    need((len(fixed), len(adjusted), len(matched)) == (160, 8, 8))
    grid = {}
    joins = 0

    for (n, g), row in zip(keys, fixed, strict=True):
        r = raw[n, g]
        v = spectrum(*(number(r[k]) for k in ("E_E0", "E_S", "E_J")))
        grid[n, g] = v
        expected = dict(N=n, g=g, **v)
        errors = []
        for p in ("a", "b"):
            value = ""
            if g in PANELS[p]:
                d = shown[p, n, g]
                need(number(d["x"]) == (g if p == "a" else n))
                value = number(d["value"])
                errors.append(abs(value - v["delta"]))
                joins += 1
            expected["shown_" + p] = value
        diff = max(errors)
        expected.update(diff=diff, flag=int(diff > LIMIT))
        verify_row(row, expected)
    need(joins == 192)

    for n, row in zip(NS, adjusted, strict=True):
        r = tuned[n]
        v = spectrum(*(number(r[k]) for k in ("E0", "E_S", "E_J")))
        stress = 2 * (number(r["E_stress"]) - v["E0"]) / v["j"]
        diff = max(abs(number(r["Delta_S"]) - v["delta"]),
                   abs(number(r["Delta_stress_check"]) - stress))
        verify_row(row, dict(N=n, g=number(r["g"]), **v, stress=stress,
                             diff=diff, flag=int(diff > LIMIT)))

    for n, row in zip(NS, matched, strict=True):
        r = cap[n]
        e, s, j = (number(r[k]) for k in ("vacuum", "s", "j"))
        var = spectrum(e, e+s, e+j)
        ref = grid[n, F(1)]
        need(abs(var["delta"] - number(r["DeltaS_J"])) < F("1e-12"))
        expected = dict(N=n)
        for k in ref:
            expected[k+"_ref"] = ref[k]
            expected[k+"_var"] = var[k]
            expected[k+"_error"] = var[k] - ref[k]

        # Independent decomposition through a mixed calibration.
        bridge = 2 * ref["s"] / j
        a, b = var["delta"] - bridge, bridge - ref["delta"]
        need(a == 2 * (s - ref["s"]) / j)
        need(b == -ref["delta"] * (j - ref["j"]) / j)
        need(a + b == expected["delta_error"])
        expected.update(s_term=a, j_term=b, original_flags=r["flags"])
        verify_row(row, expected)
        near(number(row["s_term"]) + number(row["j_term"]),
             number(row["delta_error"]))


def main():
    need(sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode)
    need(Path.cwd().resolve() == ROOT)
    need(Path(__file__).resolve() == ROOT / STUDY / "verify_fuzzy.py")
    need(Path(git("rev-parse", "--show-toplevel").decode().strip()).resolve() == ROOT)
    branch = b"codex/fuzzy-sphere-so3-mc"
    need(git("branch", "--show-current").strip() == branch)
    head = git("rev-parse", "--verify", "HEAD^{commit}").decode().strip()
    names = [CAP, STUDY+"fuzzy.md", STUDY+"fuzzy.py", STUDY+"verify_fuzzy.py"]
    sources = {}
    for name in names:
        data = read(name)
        need(data == git("cat-file", "blob", head + ":" + name))
        sources[name] = digest(data)

    public = public_tables()
    cap = capped(json.loads(git("cat-file", "blob", head + ":" + CAP)))
    outputs = {k: read(OUT+k) for k in ("all-fixed.csv", "tuned.csv", "same-g.csv")}
    proof = dict(source_commit=REV, inputs=INPUTS, sources=sources,
                 output={k: digest(v) for k, v in outputs.items()})
    receipt = STUDY + "fuzzy1.json"
    sealed = read(receipt)
    need(sealed == (json.dumps(proof, sort_keys=True, indent=2) + "\n").encode())
    tracked = git("ls-tree", "--name-only", head, "--", receipt).splitlines()
    need(tracked in ([], [receipt.encode()]))
    if tracked:
        need(sealed == git("cat-file", "blob", head + ":" + receipt))

    audit(public, cap, outputs)
    need(git("rev-parse", "HEAD").decode().strip() == head)
    need(git("branch", "--show-current").strip() == branch)
    need(all(digest(read(k)) == h for k, h in sources.items()))
    need(read(receipt) == sealed)
    need(all(read(OUT+k) == v for k, v in outputs.items()))
    print("PASS fixed=160 joins=192 tuned=8 matched=8",
          "sha256=" + digest(sealed), "committed=" + str(int(bool(tracked))))


if __name__ == "__main__":
    try:
        main()
    except BaseException as err:
        import traceback
        print("BLOCKED", type(err).__name__, [x.lineno for x in traceback.extract_tb(err.__traceback__)])
        sys.exit(1)
