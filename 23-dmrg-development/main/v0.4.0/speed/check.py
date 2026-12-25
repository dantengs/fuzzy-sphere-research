"""Submit or replay the optional pair-extension check; no change to the main N6 gate."""
import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "qa/n6"))
import audit
import submit
from submit import hashdata, need

SPEED = "v0.4.0/speed/"
EXT = SPEED + "extension/"
BUNDLE = "e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac"
RUN = "qa/n6/pair.sbatch"


def snapshot(sha):
    """Use the original N6 harness, with a distinct source archive and Slurm entry."""
    raw, rev = submit.stage(ROOT, sha)
    package = audit.files_of(raw)
    git = ["git", "-C", str(ROOT), "-c", "core.autocrlf=false"]
    for name in rev["qa"]:
        need(package[name] == subprocess.check_output(git + ["show", sha + ":" + name]), "changed " + name)
    paths = package["qa/n6/sources.txt"].decode().splitlines()
    paths += [EXT, SPEED + "check.py", SPEED + "check_pair.py"]
    archive = subprocess.check_output(git + ["archive", "--format=tar", sha, "--", *paths])
    files = audit.files_of(archive)
    spec = files[EXT + "bundle.sha256"]
    expected = audit.listed(spec)
    need(hashdata(spec) == BUNDLE and len(expected) == 12 and
         {k[len(EXT):]: hashdata(v) for k, v in files.items()
          if k.startswith(EXT) and k != EXT + "bundle.sha256"} == expected, "unexpected extension")
    for name, data in files.items():
        if name.endswith(".py"):
            compile(data, name, "exec")
    need(files[SPEED + "check.py"] == Path(__file__).read_bytes().replace(b"\r\n", b"\n"),
         "use the checker at the tested revision")
    command = b'qa/n6/gate.py "$phase" "$role"'
    base = package["qa/n6/run.sbatch"]
    need(base.count(command) == 1, "review changed N6 launcher")
    # Only substitute the driver in fresh pair processes. All ten stages retain
    # their own pinning, timing, explicit plans and independent reload checks.
    pre = b'        driver=qa/n6/gate.py\n        if [[ "$role" = pair ]]; then driver=v0.4.0/speed/check_pair.py; fi\n'
    line = next(row for row in base.splitlines() if command in row)
    package[RUN] = base.replace(line, pre + line.replace(b"qa/n6/gate.py", b'"$driver"'))
    rev.update(scope="pair-extension-N6", bundle=BUNDLE, cache_mib=96,
               archive_sha256=hashdata(archive), solver_files=len(files))
    rev["native_cache"] = rev["cache_fallback"]
    package["revision.json"] = (json.dumps(rev, sort_keys=True, indent=2) + "\n").encode()
    package.pop("source.tar")
    package.pop("staged.sha256")
    package["staged.sha256"] = "".join(f"{hashdata(v)}  {k}\n"
                                       for k, v in sorted({**files, **package}.items())).encode()
    package["source.tar"] = archive
    return package


def launch(package, tag):
    need(tag.startswith("pairenv-"), "use a new pairenv- tag")
    remote = submit.target(tag)
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:") as tar:
        for name, data in sorted(package.items()):
            rec = tarfile.TarInfo(name)
            rec.size = len(data)
            rec.mode = 0o600
            tar.addfile(rec, io.BytesIO(data))
    raw = buf.getvalue()
    cmd = f"""set -euo pipefail
umask 077
mkdir {remote}
cd {remote}
mkdir logs
cat > stage.tar
echo '{hashdata(raw)}  stage.tar' | sha256sum -c -
tar -xf stage.tar
echo '{hashdata(package["source.tar"])}  source.tar' | sha256sum -c -
tar -xf source.tar
sha256sum -c --quiet staged.sha256
bash -n {RUN}
scontrol show node -o {submit.NODE} | tr ' ' '\\n' | grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' >node.txt
read_field() {{ sed -n "s/^$1=//p" node.txt; }}
[[ $(read_field FreeMem) -gt 16384 ]]
[[ $(( $(read_field CPUEfctv) - $(read_field CPUAlloc) )) -ge 8 ]]
[[ $(( $(read_field RealMemory) - $(read_field AllocMem) )) -ge 12288 ]]
grep -Eq '^State=(MIXED|IDLE)' node.txt
sbatch --parsable --job-name=dmrg-pairenv-n6 {RUN} | tee job
"""
    print(submit.ssh(cmd, raw).decode(), flush=True)


def replay(path, sha, package):
    files = audit.files_of(path.read_bytes())
    for name, raw in package.items():
        if name != "source.tar":
            need(files[name] == raw, "specialized source differs: " + name)
    # snapshot() has already reconstructed and checked the *extended* archive.
    record = audit.audit(path, sha)
    log = files["logs/n6-" + record["job"] + ".out"].decode().splitlines()
    info = [json.loads(row.split(" ", 1)[1]) for row in log if row.startswith("PAIR_EXTENSION ")]
    guards = [row.split(" ", 3) for row in log if row.startswith("PAIR_GUARD ")]
    index = audit.listed(files["inputs.sha256"])
    bundle = audit.listed(files[EXT + "bundle.sha256"])
    overrides = {k.split("/")[-1]: h for k, h in bundle.items() if k.startswith("overlay/")}
    need(len(info) == len(guards) == 2 and len(overrides) == 8, "missing pair process")
    for (tag, _), entry, guard in zip(audit.POINTS, info, guards):
        need(entry["bundle"] == BUNDLE and entry["coupling_mib"] == 96 and entry["overrides"] == overrides
             and entry["solver_sha256"] == index["qa/n6/gate.py"]
             and entry["channels_sha256"] == index["v0.4.0/spin_dmrg/channels.py"]
             and hashdata((entry["commit"] + "\n").encode()) == bundle["source.commit"], "worker identity")
        for role in ("plan", *audit.ROLES, "combine"):
            report = json.loads(files[f"{tag}/guard-{role}.json"])
            actual = report["modules"]
            loaded = {k[len(EXT):] for k in actual if k.startswith(EXT)}
            if role == "pair":
                need(guard[1:3] == [tag, index[SPEED + "check_pair.py"]] and
                     json.loads(guard[3])["forbidden"] == 0, "pre-import guard")
                need(loaded == {k for k in bundle if k.endswith(".py")} and
                     all("v0.4.0/spin_dmrg/" + k + ".py" in actual
                         for k in ("channels", "checkpoint", "davidson")) and
                     not any("v0.4.0/spin_dmrg/" + k in actual for k in overrides), "provider isolation")
            else:
                need(not loaded, "extension leaked into " + role)
    record.update(scope="pair-extension-N6", bundle=BUNDLE, cache_mib=96)
    return record


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("sha")
    mode = args.add_mutually_exclusive_group()
    mode.add_argument("--submit", metavar="NEW_TAG")
    mode.add_argument("--receipt", type=Path)
    opt = args.parse_args()
    payload = snapshot(opt.sha)
    if opt.receipt:
        print(json.dumps(replay(opt.receipt, opt.sha, payload), indent=2, allow_nan=False))
    else:
        print(payload["revision.json"].decode(), flush=True)
        if opt.submit:
            launch(payload, opt.submit)
