"""Independent, read-only pre-release check for the Ising 6 precision campaign.

Run from this repository with python -I -B attest.py COMMIT FREEZE_SHA PAIR_SHA AUDIT_SHA
using the full script path. Only metadata are parsed. Keys and encrypted
products are streamed through SHA-256 without decoding or decryption.
The original ten parents are verified from their pinned pair lock. No
original audit directories or audit products participate in this check.
"""
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import re
import sys


BASE = Path(__file__).resolve().parents[4]
RUN = "i6_precise_20261215_v2"
ORIGINAL = "i6_all_20261215_b7a892a"
ROOT = BASE / "scratch" / "ising6" / RUN
PREVIOUS = ROOT.parent / ORIGINAL
REMOTE = "/nfs/work/researcher/" + RUN
PAIR = "1ce2deaf97cb41c19d512ad799f26d15cd997c7ac0580d4ff8ce540d241ba03a"
PREFREEZE = "38f268587cfb23b04443a698e414c431c1b704bd5a22cb445e7703db4290c39b"
ORIGINAL_REV = "b7a892aa3a02dddce4d09c78c2a0d085e3f4363e"
INHERITED = "d1bf703a8b38ac22123d2c5de73ac0fa74100849"
SIZES = range(4, 9)
COMMON = {"runner.py", "plan.md"}
ORIGINAL_ROLES = {
    "mc": COMMON | {"sample.py", "local.cpp", "local.so", "moments.py"},
    "ref": COMMON | {"reference_check.py", "reference.py"},
    "audit": COMMON | {"check.py", "audit_stats.py", "moments.py", "score.py",
                       "all_check.py", "verify_all.py", "all_score.py"},
}
ROLES = {
    "mc": COMMON | {"quad.cpp", "refine.py", "quad.so", "libquadmath.so.0"},
    "ref": COMMON,
    "audit": ORIGINAL_ROLES["audit"] | {"audit_precision.py", "reference_precision.py"},
}
SLURM = set("EligibleTime EndTime ExitCode JobId JobName JobState NodeList "
            "NumCPUs Partition RunTime StartTime SubmitTime".split())


class Mismatch(Exception):
    """Only fixed, non-sensitive labels are passed to this exception."""


def require(condition, label):
    if not condition:
        raise Mismatch(label)


def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON field")
    return obj


def check_path(path):
    allowed = path.is_relative_to(ROOT)
    if path.is_relative_to(PREVIOUS):
        parts = path.relative_to(PREVIOUS).parts
        allowed = (parts in (("pair.lock",), ("freeze.json",))
                   or (len(parts) == 2 and re.fullmatch("(mc|ref)[4-8]", parts[0])
                       and parts[1] in {"manifest.json", "product.sealed", "seal.key"}))
    require(allowed and path.resolve(strict=True) == path and path.is_file(), "metadata path")


def metadata(path, pin=None):
    check_path(path)
    raw = path.read_bytes()
    if pin is not None:
        require(hashlib.sha256(raw).hexdigest() == pin, "metadata digest")
    value = json.loads(raw, object_pairs_hook=unique)
    require(isinstance(value, dict), "JSON object")
    return value


def digest_only(path):
    check_path(path)
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for block in iter(lambda: fp.read(1 << 18), b""):
            h.update(block)
    return h.hexdigest()


def original_inputs():
    f = metadata(PREVIOUS/"freeze.json", PREFREEZE)
    lock = metadata(PREVIOUS/"pair.lock", PAIR)
    tasks = {role+str(n): (role, n) for role in ("mc", "ref") for n in SIZES}
    require(f["run"] == ORIGINAL and f["commit"] == ORIGINAL_REV
            and f["inherited"] == INHERITED and lock["frozen"] == PREFREEZE
            and set(lock["receipts"]) == set(tasks), "original pair provenance")
    result = {}
    for tag, (role, n) in tasks.items():
        receipt = lock["receipts"][tag]
        require(receipt["ok"] is True, tag+" original status")
        folder = PREVIOUS/tag
        key = digest_only(folder/"seal.key")
        sealed = digest_only(folder/"product.sealed")
        require(sealed == receipt["sealed"], tag+" original product")
        manifest = metadata(folder/"manifest.json", receipt["manifest"])
        expected = dict(run=ORIGINAL, attempt=tag, role=role, n=n, freeze=PREFREEZE,
                        source={k: f["files"][k] for k in ORIGINAL_ROLES[role]},
                        inputs={"seal.key": key}, parents={}, complete={})
        require(manifest == expected, tag+" original manifest")
        result[tag] = (receipt["manifest"], key, sealed)
    return result, f["files"]


def frozen_files(commit, pin, old_files):
    f = metadata(ROOT / "freeze.json", pin)
    require(f["parent"] == PAIR and f["parent_freeze"] == PREFREEZE, "parent lock pins")
    require(f["run"] == RUN and f["remote"] == REMOTE and f["commit"] == commit
            and f["inherited"] == INHERITED and f["branch"] == "codex/fuzzy-sphere-so3-mc",
            "frozen provenance")
    require(f["sizes"] == list(SIZES) and f["resources"] == ["normal", 1, "4G", "00:30:00"]
            and f["build"]["gcc"] == "11.5.0", "frozen configuration")
    files = f["files"]
    require(set(files) == {"campaign.py"}.union(*ROLES.values())
            and all(re.fullmatch("[a-f0-9]{64}", h) for h in files.values()),
            "frozen allowlist")
    require(all(files[k] == old_files[k] for k in ORIGINAL_ROLES["audit"] - COMMON),
            "inherited audit code")
    cmd = f["build"]["command"]
    require(files["quad.so"]=="c053ed454cb3b51cdb086508eaa31168e6cac4c02f44185f92aa266716e9b9ed"
            and files["libquadmath.so.0"]=="bfd9a0db6102cce56bc4821e4c4a91da1ca26481d7579e37cce9099e9bf5ebe2","pinned runtime")
    require(files["quad.cpp"]+"  quad.cpp" in cmd and
            "/usr/bin/g++ -std=c++17 -O3 -fPIC -ffp-contract=off -shared quad.cpp "
            "-o quad.so -lquadmath;" in cmd, "precision build")
    return files


def scheduled(tag, job, pin, runner):
    remote = REMOTE + "/" + tag
    submit = (f"cd {remote} && umask 077 && sbatch --parsable -p normal -c 1 -n 1 --mem=4G "
              f"-t 00:30:00 -J i6_{tag} --no-requeue -o scheduler.log -e scheduler.err job.sh")
    require(metadata(ROOT/tag/"job.json") == {"job": job, "command": submit}, "job request")
    script = f"""#!/bin/bash
set -eu
umask 077
export LC_ALL=C
cd {remote}
set -C
exec >attempt.log 2>&1
test "$(sha256sum runner.py | cut -d' ' -f1)" = "{runner}"
exec /usr/bin/python3 -I -B -S runner.py {pin}
"""
    require(digest_only(ROOT/tag/"job.sh") == hashlib.sha256(script.encode()).hexdigest(),
            "job entry point")
    s = metadata(ROOT / (job + ".slurm.json"))
    require(set(s) == SLURM and all(type(v) is str for v in s.values()), "Slurm schema")
    require(s["JobId"] == job and s["JobName"] == "i6_" + tag and s["Partition"] == "normal"
            and s["NodeList"] and re.fullmatch("[1-9][0-9]*", s["NumCPUs"]), "Slurm identity")
    require(s["JobState"] == "COMPLETED" and s["ExitCode"] == "0:0", "Slurm terminal state")
    submit, eligible, start, end = (datetime.strptime(s[x+"Time"], "%Y-%m-%dT%H:%M:%S")
                                    for x in ("Submit", "Eligible", "Start", "End"))
    require(re.fullmatch("[0-9]{2}:[0-5][0-9]:[0-5][0-9]", s["RunTime"]), "runtime format")
    h, m, sec = map(int, s["RunTime"].split(":"))
    runtime = timedelta(hours=h, minutes=m, seconds=sec)
    require(submit <= eligible <= start <= end and runtime == end-start, "Slurm chronology")
    return submit, end, int(s["NumCPUs"])


def attest(commit, frozen, pair_pin, audit_pin):
    require(Path.cwd() == BASE and sys.flags.isolated and sys.flags.dont_write_bytecode,
            "invocation")
    require(re.fullmatch("[0-9a-f]{40}", commit)
            and all(re.fullmatch("[0-9a-f]{64}", p) for p in (frozen, pair_pin, audit_pin)),
            "external pins")
    original, old_files = original_inputs()
    files = frozen_files(commit, frozen, old_files)
    jobs, keys, sealed = set(), {}, {}
    timings = {"pair": [], "audit": []}
    receipts = {}
    for batch, roles, pin in (("pair", ("mc", "ref"), pair_pin), ("audit", ("audit",), audit_pin)):
        lock = metadata(ROOT / (batch+".lock"), pin)
        staged = metadata(ROOT / (batch+".staged"))
        tasks = {role+str(n): (role,n) for n in SIZES for role in roles}
        require(set(lock) == {"frozen", "receipts"} and lock["frozen"] == frozen
                and set(staged) == set(tasks) == set(lock["receipts"]), batch+" coverage")
        for tag, (role, n) in tasks.items():
            folder = ROOT/tag
            receipt = metadata(folder/"receipt.json")
            require(receipt == lock["receipts"][tag] and receipt["ok"] is True
                    and set(receipt) == {"manifest","sealed","job","ok","wall","self_kb","child_kb"},
                    tag+" receipt")
            require(all(type(receipt[k]) in (int,float) and math.isfinite(receipt[k])
                        and receipt[k] > 0 for k in ("wall","self_kb")), tag+" usage")
            # Reference jobs simply reseal their own original files without a child.
            child = receipt["child_kb"]
            require(type(child) is int and (child >= 0 if role == "ref" else child > 0),
                    tag+" child usage")
            job = receipt["job"]
            require(re.fullmatch("[1-9][0-9]*", job) and job not in jobs, tag+" job ID")
            jobs.add(job)
            manifest = receipt["manifest"]
            require(re.fullmatch("[a-f0-9]{64}", manifest) and manifest == staged[tag],
                    tag+" stage binding")
            actual = metadata(folder/"manifest.json", manifest)
            keys[tag] = digest_only(folder/"seal.key")
            sealed[tag] = digest_only(folder/"product.sealed")
            require(sealed[tag] == receipt["sealed"], tag+" sealed digest")
            inputs = {"seal.key": keys[tag]}
            upstream, complete = {}, {}
            if role == "audit":
                for side in ("mc", "ref"):
                    parent = side+str(n)
                    inputs[side+".sealed"] = sealed[parent]
                    inputs[side+".key"] = keys[parent]
                    upstream[side] = receipts[parent]["manifest"]
                    complete[side] = True
            else:
                # One same-size, same-role parent only, no old audit product.
                manifest_pin, old_key, old_sealed = original[tag]
                inputs[role+".key"] = old_key
                inputs[role+".sealed"] = old_sealed
                upstream[role] = manifest_pin
                complete[role] = True
            expected = dict(run=RUN, attempt=tag, role=role, n=n, freeze=frozen,
                            source={k: files[k] for k in ROLES[role]}, inputs=inputs,
                            parents=upstream, complete=complete)
            require(actual == expected and all(v is True for v in actual["complete"].values()),
                    tag+" manifest or dependency")
            receipts[tag] = receipt
            timings[batch].append(scheduled(tag, job, manifest, files["runner.py"]))
    all_keys = set(keys.values()) | {k for _, k, _ in original.values()}
    all_products = set(sealed.values()) | {p for _, _, p in original.values()}
    require(len(jobs) == 15 and len(all_keys) == len(all_products) == 25,
            "duplicate job, key or encrypted product")
    require(max(end for _, end, _ in timings["pair"]) <= min(submit for submit, _, _ in timings["audit"]),
            "audit submission before parent completion")
    cpus = sorted({c for group in timings.values() for _, _, c in group})
    print("PASS 10 originals, 10 isolated replays, 5 audits, 15 terminal jobs, all locks. Slurm NumCPUs", cpus)


if __name__ == "__main__":
    try:
        require(len(sys.argv) == 5, "commit and three external pins required")
        attest(*sys.argv[1:])
    except Mismatch as exc:
        sys.exit("BLOCK " + str(exc))
    except Exception:
        sys.exit("BLOCK missing, malformed or unreadable metadata")
