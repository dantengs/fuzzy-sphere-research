import json, re, sys, tarfile
from hashlib import sha256
from pathlib import Path

PINS = {
    "fl1": "78714d3c9d03eef6fdc342ad7c0198645747f8ae4b684be9a6bf9dc47fdea26d",
    "fl_check1": "9ebf6c1e73f0a482625b0666315a7281f2fcd547905b8a66a94c68974f9ce821",
}
NAME = r"[a-z][a-z0-9_]{0,30}"
HEX = r"[0-9a-f]{64}"

def sha(b):
    return sha256(b).hexdigest()

def distinct(pairs):
    obj = dict(pairs)
    assert len(obj) == len(pairs)
    return obj

def parse(b):
    return json.loads(b, object_pairs_hook=distinct)

def encode(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode("ascii")

def opened(p):
    assert p.resolve(strict=True) == Path.cwd() / p and p.is_file()
    return p.open("rb")

def small(p):
    with opened(p) as f:
        b = f.read(65537)
    assert 0 < len(b) <= 65536
    return b

def scan(path, wanted):
    whole, data, seals = sha256(), {}, {}
    with opened(path) as f:
        def take(n):
            assert 0 <= n <= 262144
            b = f.read(n)
            assert len(b) == n
            whole.update(b)
            return b

        def header():
            return tarfile.TarInfo.frombuf(take(512), "ascii", "strict")

        while wanted:
            m = header()
            if m.type == b"x":
                assert 0 < m.size <= 4096
                rows = take(m.size).splitlines(True)
                assert not any(take(-m.size % 512))
                m = header()
                keys = set()
                for row in rows:
                    prefix = str(len(row)).encode() + b" "
                    assert row.startswith(prefix) and row.endswith(b"\n")
                    key, value = row[len(prefix):-1].split(b"=", 1)
                    assert key not in keys
                    keys.add(key)
                    if key == b"size":
                        assert value.isdigit()
                        m.size = int(value)
                    else:
                        assert key in (b"mtime", b"atime", b"ctime", b"uid", b"gid")
                        assert re.fullmatch(rb"-?\d+(\.\d+)?", value)
            assert m.type in (b"0", b"\0") and not m.linkname and m.size > 0
            wanted.remove(m.name)
            if m.name.endswith("/sealed.bin"):
                h, left = sha256(), m.size
                while left:
                    n = min(left, 262144)
                    h.update(take(n))
                    left -= n
                seals[m.name] = h.hexdigest()
            else:
                assert sum(map(len, data.values())) + m.size <= 131072
                data[m.name] = take(m.size)
            assert not any(take(-m.size % 512))
        assert not any(take(1024))
        while tail := f.read(65536):
            assert len(tail) % 512 == 0 and not any(tail)
            whole.update(tail)
    return whole.hexdigest(), data, seals

def verify(group, tag):
    assert group in ("filtered", "tower", "extension", "capped", "response") and re.fullmatch(NAME, tag)
    root = Path("experiments/so3_deep") / group
    folder = Path("scratch") / ("so3_" + group) / tag
    raw = small(root / "records" / (tag + ".json"))
    if group == "filtered":
        assert sha(raw) == PINS[tag]
    r = parse(raw)
    jobs = r["jobs"]
    side = lambda k: parse(small(folder / (k + ".json")))
    mb = small(folder / "manifest.json")
    doc = parse(mb)
    assert r["stage"] == doc["stage"] == tag and r["commit"] == doc["commit"]
    assert doc["format"] == "so3-cluster/1" and sha(mb) == r["manifest"]
    assert 0 < len(jobs) <= 12 and set(jobs) == set(doc["jobs"])
    assert all(re.fullmatch(NAME, k) for k in jobs)
    assert side("source") == dict(commit=r["commit"], stage=tag, manifest=sha(mb),
                                  source_tar=r["source_tar"], jobs=list(doc["jobs"]))
    ids = {k: str(v["id"]) for k, v in jobs.items()}
    pins = {k: v["freeze"] for k, v in jobs.items()}
    receipts = {k: v["receipt"] for k, v in jobs.items()}
    assert len(set(ids.values())) == len(jobs) and all(x.isdigit() for x in ids.values())
    assert side("ids") == ids and side("pins") == pins and side("receipts") == receipts
    assert side("status") == {k: {a: b for a, b in v.items() if a not in ("freeze", "receipt")}
                              for k, v in jobs.items()}
    assert all(v["state"] == "COMPLETED" and v["exit_code"] == "0:0" for v in jobs.values())
    base = {k: "scratch/so3_blind/" + k + "/" for k in jobs}
    want = {"manifest.json", "tested.json", "submitted.ids"}
    want.update(p + s for p in base.values()
                for s in ("receipt.json", "freeze.json", "VERIFIED", "sealed.bin"))
    archive, data, seals = scan(folder / "sealed.tar", want)
    assert archive == r["archive"] and data["manifest.json"] == mb
    assert data["tested.json"] == encode(pins)
    assert sorted(data["submitted.ids"].splitlines(True)) == sorted(
        (k + " " + v + "\n").encode("ascii") for k, v in ids.items())
    evidence = {}
    for k, p in base.items():
        lock, rec = data[p+"freeze.json"], data[p+"receipt.json"]
        assert sha(lock) == pins[k] and sha(rec) == receipts[k]
        assert data[p+"VERIFIED"] == (receipts[k] + "\n").encode("ascii")
        artifact = seals[p+"sealed.bin"]
        assert rec == encode(dict(status="SEALED", freeze=pins[k], artifact=artifact))
        worker = parse(lock)["worker"]
        assert re.fullmatch(HEX, worker)
        assert lock == encode(dict(format="so3-n12/1", label=k, stage=tag,
            commit=r["commit"], manifest=sha(mb), job=doc["jobs"][k], worker=worker,
            python=r["python"], packages=r["packages"]))
        evidence[k] = dict(freeze=sha(lock), receipt=sha(rec), ciphertext=artifact)
    print("PASS", tag, len(jobs), sha(raw), sha(mb), archive,
          json.dumps(evidence, sort_keys=True, separators=(",", ":")))

try:
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site
            and sys.flags.dont_write_bytecode):
        raise RuntimeError()
    verify(*sys.argv[1:])
except BaseException as exc:
    tb = exc.__traceback__
    while tb.tb_next:
        tb = tb.tb_next
    print(type(exc).__name__, tb.tb_lineno)
    sys.exit(1)
