from pathlib import Path
from hashlib import sha256
from io import BytesIO
import json
import re
import sys
import zipfile

ROOT = Path.cwd()
BASE = ROOT / "experiments/so3_deep"
STUDY = BASE / "study"
PIN = "7d383bff356cd8b79fa9177867472bc600ccd152c08870d23c1f749df82e3db4"
APPROVALS = "4cbdaf3175fd01343e71b2da4e0be77fd4a00b420d089727211350d70c66be76"

GROUPS = {
    "cm1": ("control", (5, 6)),
    "cl1": ("control", (7,)),
    "fm1": ("filtered", (5, 6)),
    "fl1": ("filtered", (7,)),
    "fx2": ("extension", (8,)),
}
DEPTHS = (1, 2, 4, 8, 12, 16, 24, 32, 48, 64)
TRIAL = {"basis.npy", "S.npy", "J.npy", "T.npy"} | {
    f"{k}_{what}_{d}.npy"
    for k in "SJT" for what in ("frame", "ritz") for d in DEPTHS
}
REFERENCE = {"basis.npy", "modes.npy"}


def require(ok):
    if not ok:
        raise ValueError()


def h(b):
    return sha256(b).hexdigest()


def read(p):
    require(p.is_file() and p.resolve(strict=True) == p)
    require(ROOT in p.parents)
    return p.read_bytes()


def unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs))
    return d


def reject(_):
    raise ValueError()


def decode(b):
    return json.loads(b, object_pairs_hook=unique, parse_constant=reject)


def encode(x):
    return (json.dumps(x, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode("ascii")


def digest(x):
    return isinstance(x, str) and re.fullmatch("[0-9a-f]{64}", x)


def positive(x):
    return type(x) is int and x > 0


def main():
    require(__debug__ and sys.flags.isolated and sys.flags.no_site
            and sys.flags.dont_write_bytecode)
    require(ROOT == Path(
        r"C:\Users\researcher\.codex\worktrees\dqcp-so3-mc\dqcp_standalone"
    ))
    raw = read(STUDY / "core1.json")
    require(h(raw) == PIN)
    cert = decode(raw)
    require(set(cert) == {"schema", "archive", "script", "sha256", "files"})
    require(cert["schema"] == "so3-summary/1")
    require(cert["archive"] == "state-summaries.zip")
    require(h(read(STUDY / "compact_states.py")) == cert["script"])

    expected = {"index.json"}
    evidence = {}
    anchors = ""
    ids = set()

    for s, (family, ns) in GROUPS.items():
        d = BASE / family
        a = s[:2] + "_check" + s[2]
        audit = s[:2] + "verify"
        labels = {s[:2] + k + str(n) for k in "rt" for n in ns}
        rb = read(d / "records" / (s + ".json"))
        ab = read(d / "records" / (a + ".json"))
        pb = read(d / "proofs" / (a + ".json"))
        vb = read(d / "reviews" / (a + ".json"))
        cb = read(d / (family + "1.json"))
        anchors += h(vb) + h(cb)
        rec, ar, proof, review, pub = map(decode, (rb, ab, pb, vb, cb))
        plan = decode(read(d / "plan.json"))
        require(rec["stage"] == s and ar["stage"] == a)
        require(rec["cluster"] == ar["cluster"] == "ResearchCluster")
        require(review["cleared"] is True and proof["verified"] is True)
        require(review["stage"] == proof["stage"] == a)
        require(review["proof"] == h(pb))
        require(review["review_sha256"] ==
                h(read(d / "reviews" / (a + ".md"))))
        require(proof["records"] == {s: h(rb), a: h(ab)})
        require(set(rec["jobs"]) == set(plan["stages"][s]["jobs"]) == labels)
        require(set(ar["jobs"]) == {audit})
        require(set(proof["jobs"]) == labels | {audit})
        require(plan["stages"][a]["source"] == s)
        require(pub["ticket"] == family + "1")
        require(pub["schema"] == "so3-publication-receipt/2")
        require(digest(pub["sha256"]) and digest(pub["sources"]))
        plan_key = (d / "plan.json").relative_to(ROOT).as_posix()
        require(proof["sources"][plan_key] == h(read(d / "plan.json")))

        if family != "control":
            ob = read(d / "proofs" / ("ordered_" + a + ".json"))
            order = decode(ob)
            require(h(ob) == review["ordered"])
            require(order["ordered_replay"] is True)
            require(order["stage"] == a and order["sizes"] == list(ns))
            paths = [d / "proofs" / (a + ".json"), d / "check_order.py"]
            require(order["sources"] == {
                p.relative_to(ROOT).as_posix(): h(read(p)) for p in paths
            })

        for name, job in {**rec["jobs"], **ar["jobs"]}.items():
            require(job["state"] == "COMPLETED" and job["exit_code"] == "0:0")
            require(job["partition"] == "normal" and job["cpus_per_task"] == "1")
            require(job["receipt"] == proof["jobs"][name]["receipt"])
            require(positive(job["id"]) and job["id"] not in ids)
            ids.add(job["id"])

        prefix = s + "/receipts/"
        expected.update(prefix + x for x in (
            "manifest.json", "submitted.ids", "tested.json"
        ))
        for name in labels:
            expected.update(s + "/" + name + "/" + x for x in (
                "result.json", "runtime.json"
            ))
            parent = prefix + "scratch/so3_blind/" + name + "/"
            expected.update(parent + x for x in (
                "freeze.json", "receipt.json", "VERIFIED"
            ))
        evidence[s] = (rec, proof, plan, pub, h(rb), h(pb), audit)

    require(h(anchors.encode("ascii")) == APPROVALS)
    require(len(ids) == 19)
    require(len(expected) == 86 and set(cert["files"]) == expected)
    archive = read(ROOT / "scratch/so3_deep/core1/state-summaries.zip")
    require(h(archive) == cert["sha256"])

    with zipfile.ZipFile(BytesIO(archive)) as z:
        require(z.namelist() == sorted(expected))
        require(not z.comment)
        files = {}
        for item in z.infolist():
            name = item.filename
            require(item.orig_filename == name and name in expected)
            require(not item.is_dir() and not item.extra and not item.comment)
            require(item.create_system == 3)
            require(item.external_attr == 0o100600 << 16)
            require(item.compress_type == zipfile.ZIP_DEFLATED)
            require(not item.flag_bits & 1)
            require(0 < item.file_size <= 128 * 1024**2)
            b = z.read(item)
            require(h(b) == cert["files"][name])
            files[name] = b

    index = decode(files["index.json"])
    require(set(index) == set(GROUPS))
    require(encode(index)[:-1] == files["index.json"])
    count = 0

    for s, (family, ns) in GROUPS.items():
        rec, proof, plan, pub, source, proof_hash, audit = evidence[s]
        part = index[s]
        require(set(part) == {
            "stage", "study", "source", "proof", "published", "audit",
            "archive", "reader", "jobs"
        })
        require(part["stage"] == s and part["study"] == family)
        require(part["source"] == source and part["proof"] == proof_hash)
        require(part["published"] == pub["sha256"])
        require(part["audit"] == audit and part["archive"] == rec["archive"])
        require(re.fullmatch("[1-9][0-9]*", part["reader"]))
        require(set(part["jobs"]) == set(rec["jobs"]))

        prefix = s + "/receipts/"
        mb = files[prefix + "manifest.json"]
        require(h(mb) == rec["manifest"])
        manifest = decode(mb)
        require(manifest["format"] == "so3-cluster/1")
        require(manifest["stage"] == s and manifest["commit"] == rec["commit"])
        require(set(manifest["jobs"]) == set(rec["jobs"]))
        require(all(manifest["git"][k] == v
                    for k, v in proof["sources"].items()))
        tested = {k: v["freeze"] for k, v in rec["jobs"].items()}
        require(files[prefix + "tested.json"] == encode(tested))
        submitted = files[prefix + "submitted.ids"].decode("ascii").splitlines()
        require(sorted(submitted) == sorted(
            k + " " + str(v["id"]) for k, v in rec["jobs"].items()
        ))

        for name, j in rec["jobs"].items():
            count += 1
            meta = proof["jobs"][name]
            task = manifest["jobs"][name]
            spec = plan["stages"][s]["jobs"][name]
            case = spec["cases"]
            mode = "trial" if name[2] == "t" else "reference"
            require(case["kind"] == mode and case["n"] == int(name[3:]))
            require(task["entry"] == "control_worker")
            require(task["scope"] == "control" and task["interface"] == "none")
            require(task["inputs"] == {})
            require(task["reference"] is (family == "control" or mode == "reference"))
            require(task["expect"] == ["result.json", "states.npz"])
            worker = "experiments/so3_mc/n12/"
            modules = {worker + Path(p).name: proof["sources"][p]
                       for p in plan["modules"][mode]}
            modules[worker + "cases.json"] = h(encode(case))
            require(task["files"] == modules)

            parent = prefix + "scratch/so3_blind/" + name + "/"
            fb = files[parent + "freeze.json"]
            sb = files[parent + "receipt.json"]
            require(h(fb) == j["freeze"])
            require(h(sb) == j["receipt"] == meta["receipt"])
            require(files[parent + "VERIFIED"] == (h(sb) + "\n").encode())
            lock = decode(fb)
            require(lock == dict(
                format="so3-n12/1", label=name, commit=rec["commit"],
                manifest=rec["manifest"], stage=s, job=task,
                worker="8d9692e43e94e57e2061c363ef9034723200ddb0a779f99eb09883c7de0c18c9",
                python=rec["python"], packages=rec["packages"]
            ))

            data = part["jobs"][name]
            require(set(data) == {
                "state_bytes", "vector_hash", "arrays",
                "ciphertext", "ciphertext_bytes"
            })
            require(positive(data["state_bytes"]) and positive(data["ciphertext_bytes"]))
            require(digest(data["vector_hash"]) and digest(data["ciphertext"]))
            require(decode(sb) == dict(
                status="SEALED", freeze=j["freeze"], artifact=data["ciphertext"]
            ))
            require(set(data["arrays"]) == (TRIAL if mode == "trial" else REFERENCE))
            require(all(positive(v) for v in data["arrays"].values()))

            path = s + "/" + name + "/"
            result = files[path + "result.json"]
            runtime = files[path + "runtime.json"]
            require(h(result) == meta["sha256"] and h(runtime) == meta["runtime"])
            obj, rt = decode(result), decode(runtime)
            require(set(obj) == {"schema", "label", "case", "result", "vector_hash"})
            require(obj["schema"] == "so3-control/1" and obj["label"] == name)
            require(obj["case"] == case and obj["vector_hash"] == data["vector_hash"])
            require(rt["job"] == str(j["id"]) and rt["freeze"] == j["freeze"])
            require(rt["node"].split(".")[0] == j["node"].split(".")[0])
            require(rt["returncode"] == 0 and rt["threads"] == 1)
            require(rt["task"] == h(encode(dict(
                label=name, entry=task["entry"], reference=task["reference"],
                interface=task["interface"], sources=[]
            ))))
            metrics = rt["metrics"]
            require(metrics["peak_kib"] == meta["peak_kib"])
            require(metrics["numba_threads"] is None)
            require(all(lib.get("num_threads") == 1
                        for lib in metrics["blas"] if lib["user_api"] == "blas"))

    require(count == 14)
    print("PASS", "stages=5", "jobs=14", "members=86", cert["sha256"])


try:
    main()
except BaseException as exc:
    import traceback
    print("BLOCKED",type(exc).__name__,[f.lineno for f in traceback.extract_tb(exc.__traceback__)])
    raise SystemExit(1) from None
