"""Reversible removal of machine paths from the frozen analysis records.

    python -X utf8 -B analysis/tools/redact.py redact  PRIVATE.json DIR     # replace roots by ${NAME} tokens
    python -X utf8 -B analysis/tools/redact.py restore PRIVATE.json DIR OUT # byte-exact copy of the originals
    python -X utf8 -B analysis/tools/redact.py check   [PRIVATE.json] DIR   # list remaining machine paths

The frozen files (freeze*.json, CODE_MANIFEST-listed configs and docs, receipts, run records) recorded the
absolute paths of the machine where they were frozen.  The repository keeps them with every such root replaced
by a token ${NAME} (also in its backslash, JSON-escaped and \\u-escaped spellings: ${NAME|bs}, ${NAME|json},
${NAME|u}, ${NAME|ujson}).  PRIVATE.json maps NAME -> root and is kept outside the repository.

DIR/REDACTIONS.json lists every changed file with the SHA-256 of the original and of the redacted bytes.
`restore` rebuilds the originals and verifies each SHA-256, so the freezes and manifests can be checked on
the machine that holds PRIVATE.json.  A rerun of a frozen step from the repository runs on a restored copy.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

RECORD = "REDACTIONS.json"
TOKEN = re.compile(r"\$\{[A-Z0-9_]+(\|(bs|json|u|ujson))?\}")
# absolute paths that must not remain after redaction (drive letters, cluster and home mounts); further
# machine-specific words (user or host names) are read from the "_leak" list of PRIVATE.json
LEAK = r"(?i)\b[a-z]:[\\/]{1,2}[\w.]|/nfs/|/mnt/[a-z]/|/home/[^/\s]+|/Users/[^/\s]+"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def variants(name, root):
    fs = root.replace("\\", "/").rstrip("/")
    bs = fs.replace("/", "\\")
    out = {f"${{{name}}}": fs, f"${{{name}|bs}}": bs, f"${{{name}|json}}": bs.replace("\\", "\\\\")}
    u = json.dumps(fs, ensure_ascii=True)[1:-1]
    uj = json.dumps(bs, ensure_ascii=True)[1:-1]
    if u != fs:
        out[f"${{{name}|u}}"] = u
    if uj != out[f"${{{name}|json}}"]:
        out[f"${{{name}|ujson}}"] = uj
    return out


def table(private):
    roots = {k: v for k, v in json.loads(Path(private).read_text(encoding="utf-8")).items() if not k.startswith("_")}
    t = {}
    for name, root in roots.items():
        t.update(variants(name, root))
    return sorted(t.items(), key=lambda kv: -len(kv[1]))      # longest spelling first


def text_files(d):
    for p in sorted(Path(d).rglob("*")):
        if p.is_file() and p.name != RECORD and "results" not in p.relative_to(d).parts[:-1]:
            b = p.read_bytes()
            try:
                b.decode("utf-8")
            except UnicodeDecodeError:
                continue
            yield p, b


def redact(private, d):
    d = Path(d); t = table(private); rec = {}
    for p, b in text_files(d):
        s = b.decode("utf-8")
        if TOKEN.search(s):
            pre = {m.group(0) for m in TOKEN.finditer(s)}
            clash = [k for k, _ in t if k in pre]
            if clash:
                sys.exit(f"{p}: already contains tokens {clash}; refusing (not reversible)")
        r = s
        for tok, val in t:
            r = r.replace(val, tok)
        if r != s:
            nb = r.encode("utf-8")
            rel = p.relative_to(d).as_posix()
            rec[rel] = dict(original_sha256=sha(b), redacted_sha256=sha(nb),
                            tokens=sorted({tok for tok, _ in t if tok in r}))
            p.write_bytes(nb)
    old = json.loads((d / RECORD).read_text(encoding="utf-8")) if (d / RECORD).exists() else {}
    old.update(rec)
    (d / RECORD).write_text(json.dumps(dict(sorted(old.items())), indent=1) + "\n", encoding="utf-8")
    print(f"redacted {len(rec)} files; record {d / RECORD}")


def restore(private, d, out):
    d, out = Path(d), Path(out); t = table(private)
    rec = json.loads((d / RECORD).read_text(encoding="utf-8"))
    bad = 0
    for p, b in text_files(d):
        rel = p.relative_to(d).as_posix(); q = out / rel; q.parent.mkdir(parents=True, exist_ok=True)
        if rel in rec:
            s = b.decode("utf-8")
            if sha(b) != rec[rel]["redacted_sha256"]:
                print(f"CHANGED SINCE REDACTION {rel}"); bad += 1
            for tok, val in sorted(t, key=lambda kv: -len(kv[0])):
                s = s.replace(tok, val)
            b = s.encode("utf-8")
            if sha(b) != rec[rel]["original_sha256"]:
                print(f"RESTORE MISMATCH {rel}"); bad += 1
        q.write_bytes(b)
    for p in Path(d).rglob("*"):                               # binary files unchanged
        if p.is_file() and not (out / p.relative_to(d)).exists() and "results" not in p.relative_to(d).parts[:-1]:
            (out / p.relative_to(d)).parent.mkdir(parents=True, exist_ok=True)
            (out / p.relative_to(d)).write_bytes(p.read_bytes())
    print(f"restored {len(rec)} files into {out}; mismatches {bad}")
    sys.exit(1 if bad else 0)


def check(d, private=None):
    words = json.loads(Path(private).read_text(encoding="utf-8")).get("_leak", []) if private else []
    leak = re.compile("|".join([LEAK] + [re.escape(w) for w in words]), re.I)
    n = 0
    for p, b in text_files(Path(d)):
        if p.resolve() == Path(__file__).resolve():
            continue                                           # the pattern above
        for i, line in enumerate(b.decode("utf-8").splitlines(), 1):
            if leak.search(line):
                print(f"{p}:{i}: {line.strip()[:160]}"); n += 1
    print(f"{n} lines with machine paths")
    sys.exit(1 if n else 0)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["redact"] and len(a) == 3:
        redact(a[1], a[2])
    elif a[:1] == ["restore"] and len(a) == 4:
        restore(a[1], a[2], a[3])
    elif a[:1] == ["check"] and len(a) in (2, 3):
        check(a[-1], a[1] if len(a) == 3 else None)
    else:
        sys.exit(__doc__)
