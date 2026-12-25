"""Local control plane. No numerical payload is read until release."""
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import zipfile

from cryptography.fernet import Fernet

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[3]
HOST = "ResearchCluster"
FILES = dict(mc=("quad.cpp","refine.py"), ref=(),
             audit=("check.py", "audit_stats.py", "score.py", "moments.py", "verify_all.py",
                    "all_check.py", "all_score.py","reference_precision.py","audit_precision.py"))
PIN = "d1bf703a8b38ac22123d2c5de73ac0fa74100849"
INHERITED = {"moments.py","audit_stats.py","score.py","check.py"}
ORIGINAL = {"verify_all.py","all_score.py","all_check.py"}
V6 = "b7a892aa3a02dddce4d09c78c2a0d085e3f4363e"
PREVIOUS = BASE/"scratch"/"ising6"/"i6_all_20261215_b7a892a"
PAIR = "1ce2deaf97cb41c19d512ad799f26d15cd997c7ac0580d4ff8ce540d241ba03a"
PREFREEZE = "38f268587cfb23b04443a698e414c431c1b704bd5a22cb445e7703db4290c39b"
BRANCH = "codex/fuzzy-sphere-so3-mc"


def require(condition):
    if not condition:
        raise RuntimeError("control or integrity failure")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git(*args):
    return subprocess.check_output(["git", "-C", str(BASE), *args])


def ssh(cmd, data=None):
    p = subprocess.run(["ssh", "-o", "BatchMode=yes", HOST, cmd], input=data,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode:
        raise RuntimeError("remote operation failed " + str(p.returncode))
    return p.stdout


def write(path, x):
    raw = json.dumps(x, sort_keys=True, separators=(",", ":")).encode()
    with path.open("xb") as f:
        f.write(raw)
    return sha(raw)


def read(path, digest=None):
    raw = path.read_bytes()
    if digest is not None:
        require(re.fullmatch("[0-9a-f]{64}", digest) and sha(raw) == digest)
    return json.loads(raw)


def freeze():
    root.mkdir(parents=True, exist_ok=False)
    commit = git("rev-parse", "HEAD").decode().strip()
    snap = root/"source"
    snap.mkdir()
    files = set(sum(FILES.values(), ())) | {"plan.md", "runner.py", "campaign.py"}
    listing = {}
    for name in sorted(files):
        path, version = HERE/name, commit
        if name in INHERITED:
            path, version = HERE.parents[1]/"ising5"/name, PIN
        elif name in ORIGINAL:
            path, version = HERE.parent/name, V6
        raw = git("show", version+":"+path.relative_to(BASE).as_posix())
        require(raw == path.read_bytes())
        (snap/name).write_bytes(raw)
        listing[name] = sha(raw)
    # Build once on the login host. No physical calculation runs here.
    ssh("umask 077; mkdir -m 700 "+remote)
    cpp = (snap/"quad.cpp").read_bytes()
    flags = "-std=c++17 -O3 -fPIC -ffp-contract=off -shared"
    build = (f"set -eu; umask 077; export LC_ALL=C; cd {remote}; mkdir build; cd build; "
             f"cat >quad.cpp; echo '{sha(cpp)}  quad.cpp' | sha256sum -c - >/dev/null; "
             "test $(/usr/bin/g++ -dumpfullversion) = 11.5.0; "
             f"/usr/bin/time -o cost -f '%e %U %S %M' /usr/bin/g++ {flags} quad.cpp -o quad.so -lquadmath; "
             "cat quad.so")
    binary = ssh(build, cpp)
    require(binary.startswith(b"\x7fELF"))
    (snap/"quad.so").write_bytes(binary)
    listing["quad.so"] = sha(binary)
    require(listing["quad.so"]=="c053ed454cb3b51cdb086508eaa31168e6cac4c02f44185f92aa266716e9b9ed")
    runtime = ssh("cat /usr/lib64/libquadmath.so.0")
    require(sha(runtime)=="bfd9a0db6102cce56bc4821e4c4a91da1ca26481d7579e37cce9099e9bf5ebe2")
    (snap/"libquadmath.so.0").write_bytes(runtime)
    listing["libquadmath.so.0"] = sha(runtime)
    cost = ssh(f"cd {remote}/build && cat cost").decode().strip()
    p = dict(parent=PAIR, parent_freeze=PREFREEZE, run=run, branch=BRANCH, commit=commit, inherited=PIN, files=listing,
             build=dict(command=build, wall_user_system_kb=cost, gcc="11.5.0"),
             sizes=list(range(4, 9)), remote=remote, resources=["normal", 1, "4G", "00:30:00"])
    sha_id = write(root/"freeze.json", p)
    print("frozen", sha_id, flush=True)
    return sha_id


def tags(batch):
    require(batch in ("pair", "audit"))
    for n in range(4, 9):
        for role in (("mc", "ref") if batch == "pair" else ("audit",)):
            yield role+str(n), role, n


def stage(batch, frozen, lock):
    if batch == "audit":
        parents = read(root/"pair.lock", lock)
        require(parents["frozen"] == frozen and set(parents["receipts"]) == {x[0] for x in tags("pair")})
    earlier = read(PREVIOUS/"pair.lock",PAIR)
    require(earlier["frozen"]==PREFREEZE)
    jobs = {}
    for tag, role, n in tags(batch):
        path = root/tag
        path.mkdir()
        sources = {k: (root/"source"/k).read_bytes() for k in (*FILES[role], "runner.py", "plan.md")}
        if role == "mc":
            for name in ("quad.so","libquadmath.so.0"):
                sources[name] = (root/"source"/name).read_bytes()
        require(all(config["files"][k] == sha(v) for k,v in sources.items()))
        files = dict(sources)
        files["seal.key"] = Fernet.generate_key()
        upstream, complete = {}, {}
        if role == "audit":
            for side in ("mc", "ref"):
                p = root/(side+str(n))
                receipt = parents["receipts"][p.name]
                upstream[side] = receipt["manifest"]
                complete[side] = receipt["ok"]
                files[side+".sealed"] = (p/"product.sealed").read_bytes()
                require(sha(files[side+".sealed"]) == receipt["sealed"])
                files[side+".key"] = (p/"seal.key").read_bytes()
        else:
            p = PREVIOUS/tag
            receipt = earlier["receipts"][tag]
            original = read(p/"manifest.json",receipt["manifest"])
            require(receipt["ok"] and original["role"]==role and original["n"]==n
                    and original["freeze"]==PREFREEZE)
            upstream[role] = receipt["manifest"]
            complete[role] = True
            files[role+".sealed"] = (p/"product.sealed").read_bytes()
            files[role+".key"] = (p/"seal.key").read_bytes()
            require(sha(files[role+".sealed"])==receipt["sealed"] and
                    sha(files[role+".key"])==original["inputs"]["seal.key"])
        manifest = dict(run=run, attempt=tag, role=role, n=n, freeze=frozen,
                        source={k: sha(v) for k, v in sources.items()},
                        inputs={k: sha(v) for k, v in files.items() if k not in sources},
                        parents=upstream, complete=complete)
        digest = write(path/"manifest.json", manifest)
        files["manifest.json"] = (path/"manifest.json").read_bytes()
        (path/"seal.key").write_bytes(files["seal.key"])
        rd = remote+"/"+tag
        script = f"""#!/bin/bash
set -eu
umask 077
export LC_ALL=C
cd {rd}
set -C
exec >attempt.log 2>&1
test "$(sha256sum runner.py | cut -d' ' -f1)" = "{sha(sources['runner.py'])}"
exec /usr/bin/python3 -I -B -S runner.py {digest}
"""
        files["job.sh"] = script.encode()
        (path/"job.sh").write_bytes(files["job.sh"])
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w") as tf:
            for name, data in files.items():
                info = tarfile.TarInfo(name)
                info.size, info.mode = len(data), 0o400
                tf.addfile(info, io.BytesIO(data))
        ssh(f"set -e; umask 077; mkdir -m 700 {rd}; cd {rd}; tar -xf -", buf.getvalue())
        jobs[tag] = digest
    # Finish staging all snapshots and keys before any worker starts.
    print("staged", write(root/(batch+".staged"), jobs), flush=True)
    for tag in jobs:
        rd = remote+"/"+tag
        cmd = (f"cd {rd} && umask 077 && sbatch --parsable -p normal -c 1 -n 1 --mem=4G "
               f"-t 00:30:00 -J i6_{tag} --no-requeue -o scheduler.log -e scheduler.err job.sh")
        job = ssh(cmd).decode().strip().split(";")[0]
        require(job.isdigit())
        write(root/tag/"job.json", dict(job=job, command=cmd))
        print("submitted", tag, job, flush=True)


def collect(batch, frozen):
    receipts = {}
    jobs = read(root/(batch+".staged"))
    require(set(jobs) == {x[0] for x in tags(batch)})
    for tag, role, n in tags(batch):
        path = root/tag
        rd = remote+"/"+tag
        cmd = f"cd {rd} && if test -f receipt.json; then cat receipt.json; fi"
        raw = ssh(cmd)
        if not raw:
            print(tag, "pending or interrupted")
            continue
        receipt = json.loads(raw)
        require(set(receipt) == {"manifest", "sealed", "job", "ok", "wall", "self_kb", "child_kb"})
        require(receipt["job"] == read(path/"job.json")["job"] and
                receipt["manifest"] == jobs[tag] == sha((path/"manifest.json").read_bytes()))
        require(read(path/"manifest.json", receipt["manifest"])["freeze"] == frozen)
        for name, digest in (("receipt.json", sha(raw)), ("product.sealed", receipt["sealed"])):
            item = path/name
            if not item.exists():
                blob = raw if name == "receipt.json" else ssh(f"cd {rd} && cat product.sealed")
                require(sha(blob) == digest)
                with item.open("xb") as fp:
                    fp.write(blob)
            require(sha(item.read_bytes()) == digest)
        receipts[tag] = receipt
        print(tag, "sealed" if receipt["ok"] else "sealed failure", receipt["sealed"][:12])
    if len(receipts) == len(jobs):
        pin = write(root/(batch+".lock"), dict(frozen=frozen, receipts=receipts))
        print("locked", pin)


def release(frozen, pair_pin, audit_pin):
    locks = [read(root/(batch+".lock"), pin) for batch, pin in
             (("pair", pair_pin), ("audit", audit_pin))]
    for batch, record in zip(("pair", "audit"), locks):
        require(record["frozen"] == frozen and
                set(record["receipts"]) == {x[0] for x in tags(batch)})
        for tag, receipt in record["receipts"].items():
            m = read(root/tag/"manifest.json", receipt["manifest"])
            require(m["freeze"] == frozen and m["attempt"] == tag)
            require(sha((root/tag/"product.sealed").read_bytes()) == receipt["sealed"])
            require(sha((root/tag/"seal.key").read_bytes()) == m["inputs"]["seal.key"])
            require(m["run"]==run and m["n"]==int(tag[-1]) and m["role"]==tag[:-1])
            expected = set(FILES[m["role"]]) | {"runner.py","plan.md"}
            if m["role"] == "mc":
                expected.update(("quad.so","libquadmath.so.0"))
            require(m["source"] == {k:config["files"][k] for k in expected})
            require(receipt["ok"])
            if batch == "pair":
                origin = read(PREVIOUS/"pair.lock",PAIR)["receipts"][tag]
                require(origin["ok"] and origin["manifest"]==m["parents"][m["role"]]
                        and origin["sealed"]==m["inputs"][m["role"]+".sealed"])
            if batch == "audit":
                for side in ("mc", "ref"):
                    other = locks[0]["receipts"][side+tag[-1]]
                    require(sha((root/(side+tag[-1])/"seal.key").read_bytes()) == m["inputs"][side+".key"])
                    require(other["sealed"] == m["inputs"][side+".sealed"] and
                            other["manifest"] == m["parents"][side] and
                            other["ok"] == m["complete"][side])
    out = root/"released"
    out.mkdir()
    for lock in locks:
        for tag, receipt in lock["receipts"].items():
            # Never open any data for a failed or unaudited size.
            if not all(locks[0]["receipts"][side+tag[-1]]["ok"] for side in ("mc", "ref")):
                continue
            p = root/tag
            data = (p/"product.sealed").read_bytes()
            require(sha(data) == receipt["sealed"])
            (out/tag).mkdir()
            with zipfile.ZipFile(io.BytesIO(Fernet((p/"seal.key").read_bytes()).decrypt(data))) as z:
                require(z.testzip() is None)
                for name in z.namelist():
                    if name.endswith(".npz") or name.endswith(".log"):
                        continue
                    require(Path(name).name == name)
                    with (out/tag/name).open("xb") as f:
                        f.write(z.read(name))
    print("released", out)


if __name__ == "__main__":
    _, verb, run, *args = sys.argv
    require(sys.flags.isolated and sys.flags.dont_write_bytecode and
            run=="i6_precise_20261215_v2" and Path.cwd() == BASE)
    require(git("branch", "--show-current").decode().strip() == BRANCH)
    git("merge-base", "--is-ancestor", V6, "HEAD")
    root = BASE/"scratch"/"ising6"/run
    remote = "/nfs/work/researcher/"+run
    if verb == "freeze":
        freeze()
    else:
        frozen = args[0]
        config = read(root/"freeze.json", frozen)
        require(config["run"] == run and config["remote"] == remote)
        for name, digest in config["files"].items():
            require(sha((root/"source"/name).read_bytes()) == digest)
        require(sha(Path(__file__).read_bytes()) == config["files"]["campaign.py"])
        if verb == "pair":
            stage(verb, frozen, None)
        elif verb == "audit":
            stage(verb, frozen, args[1])
        elif verb == "collect":
            collect(args[1], frozen)
        elif verb == "release" and args[3:] == ["--decisions-locked"]:
            release(frozen, args[1], args[2])
        else:
            raise ValueError("unrecognized action")
