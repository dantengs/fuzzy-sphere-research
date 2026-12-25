"""Stage, collect and replay only the registered T-matching samples."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
import time

from start import HERE, WARM, NODE

sys.path.insert(0, str(WARM))
import cluster
import review
from design import digest, need, read
from cluster import files_of, hashdata, ssh, state, ROOT, MEM_GIB

FOLDER = HERE.parents[1]/"results_cluster/t_matching"
REMOTE = "/work/example/dqcp_dmrg/t-matching-1223"
CASES = read(HERE/"cases.json")
PREFIX = HERE.relative_to(ROOT).as_posix()
BASE = "9c95690bf7a26c5641c5d5e2e9ffa46be06149fb"


def archive(sha):
    """Require every byte of the old experiment, including worker and measurement, unchanged."""
    frozen = cluster.archive(BASE)[1]
    paths = [*frozen, *(f"{PREFIX}/{p}" for p in ("PLAN.md", "start.py", "cases.json", "deploy.py"))]
    need(re.fullmatch("[a-f0-9]{40}", sha), "invalid revision")
    blob = subprocess.check_output(["git", "-C", str(ROOT), "-c", "core.autocrlf=false",
                                    "archive", "--format=tar", sha, "--", *paths])
    content = files_of(blob)
    need(set(content) == set(paths) and all(content[k] == b for k, b in frozen.items()), "changed worker")
    for path, body in content.items():
        if path.endswith(".py"):
            compile(body, path, "exec")
    script = content["v0.4.0/scripts/spin5_t_warm/run.sbatch"].decode()
    for old, new, count in (("example-node-384-2", NODE, 2), ("-le 65536", "-le 49152", 1),
                            ('"$here/worker.py"', '"$base/t_matching/start.py"', 1)):
        need(script.count(old) == count, "unexpected original launch script")
        script = script.replace(old, new)
    content["wrapper.sbatch"] = script.encode()
    return blob, content


def remote(tag):
    need(re.fullmatch("[a-z][a-z0-9_-]{1,28}", tag), "invalid tag")
    return REMOTE+"/"+tag


def confirm_gate(key, case):
    if key == "confirm":
        seal = FOLDER/"proposal.json"
        need(digest(seal) == case["proposal_sha256"] and case["N"] == 10
             and case["reference"] == "calibration_n10/dmrg/confirm/stress.json"
             and digest(review.BASE/"calibration_n10/dmrg/confirm/schedule.json") == case["schedule_sha256"]
             and abs(read(seal)["curves"]["final"]["cold"]["root"] - case["g"]) < 2.e-13,
             "confirmation must be at the original common g, after the endpoint seal")


def stage(tag, key, sha, submit):
    blob, content = archive(sha)
    case = CASES[key]
    confirm_gate(key, case)
    n = case["N"]
    for name, body in content.items():
        if name != "wrapper.sbatch":
            need((ROOT/name).read_bytes() == body, "uncommitted "+name)
    record = dict(sha=sha, archive_sha256=hashdata(blob), files=len(content), N=n, g=case["g"],
                  tag=tag, node=NODE, cores=16, mem_gib=MEM_GIB[n], case=key)
    print(json.dumps(record), flush=True)
    if not submit:
        return
    content["revision.json"] = (json.dumps(record, sort_keys=True)+"\n").encode()
    index = "\n".join(f"{hashdata(v)}  {k}" for k, v in sorted(content.items()))
    cmd = f"""set -euo pipefail
umask 077
mkdir -p {REMOTE}
mkdir {remote(tag)}
cd {remote(tag)}
mkdir logs
cat >source.tar
echo '{hashdata(blob)}  source.tar' | sha256sum -c -
test "$(git get-tar-commit-id <source.tar)" = {sha}
tar -xf source.tar
cat >wrapper.sbatch <<'END'
{content['wrapper.sbatch'].decode().rstrip()}
END
cat >revision.json <<'END'
{content['revision.json'].decode().strip()}
END
cat >staged.sha256 <<'END'
{index}
END
sha256sum --quiet -c staged.sha256
bash -n wrapper.sbatch
scontrol show node -o {NODE} | tr ' ' '\\n' | grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' >node.txt
cat node.txt
field() {{ sed -n "s/^$1=//p" node.txt; }}
[[ $(field State) = IDLE && $(field CPUAlloc) = 0 && $(field AllocMem) = 0 ]]
[[ $(field FreeMem) -gt {1024*(MEM_GIB[n]+4)} && $(field CPUEfctv) -ge 32 ]]
test -z "$(squeue -p normal -w {NODE} -h -o '%i')"
sbatch --parsable --mem={MEM_GIB[n]}G --job-name=tmatch-{key} wrapper.sbatch {n} forward | tee job
"""
    print(ssh(cmd, blob).decode(), flush=True)


def fetch(tag, job):
    need(job.isdecimal(), "invalid job")
    folder = remote(tag)
    while True:
        status = state(folder, job)
        print(tag, job, status, flush=True)
        if status not in ("PENDING", "CONFIGURING", "RUNNING", "COMPLETING"):
            break
        time.sleep(10)
    cmd = f"""set -euo pipefail
cd {folder}
test "$(cat job)" = {job}
test -s logs/{job}.final
if grep -q ' JobState=COMPLETED ' logs/{job}.final; then
    sha256sum --quiet -c inputs.sha256
fi
find . -type f \\( -name job -o -name node.txt -o -name revision.json -o -name '*.sha256' \\
  -o -path './logs/*' -o -path './warm/*/*.json' -o -path './warm/*/checkpoints/*/COMPLETE' \\) \\
  | sed 's|^./||' | LC_ALL=C sort | tar -czf - -T -
"""
    raw = ssh(cmd)
    data = files_of(raw)
    need(data["job"].decode().strip() == job and f"logs/{job}.final" in data, "missing receipt")
    need(all(re.fullmatch("[a-zA-Z0-9_./-]+", k) and ".." not in k.split("/") and not k.startswith("/")
             and k.endswith((".json", ".rss", ".out", ".final", ".start", ".sha256", "job", "node.txt", "COMPLETE"))
             for k in data), "unexpected entry")
    FOLDER.mkdir(parents=True, exist_ok=True)
    path = FOLDER/f"{tag}-{job}.tar.gz"
    with path.open("xb") as f:
        f.write(raw)
    need(digest(path) == hashdata(raw), "copy failed")
    print(path, digest(path))


def replay(path, key):
    case = CASES[key]
    confirm_gate(key, case)
    n = case["N"]
    old = review.NODE, review.G, review.REFS, review.archive
    try:
        review.NODE = NODE
        review.G = {n: case["g"]}
        review.REFS = {n: case["reference"]}
        review.archive = archive
        r = review.review(path, repo=True)
    finally:
        review.NODE, review.G, review.REFS, review.archive = old
    rev = r["revision"]
    staged = json.loads(subprocess.check_output(["git", "-C", str(ROOT), "show",
                                                rev["sha"]+":"+PREFIX+"/cases.json"]))
    need(staged[key] == case, "changed case metadata")
    need(rev["case"] == key and rev["N"] == n and rev["g"] == case["g"]
         and rev["node"] == NODE and not rev.get("reverse"), "unexpected case")
    return r


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag")
    p.add_argument("--case", choices=list(CASES))
    p.add_argument("--sha")
    p.add_argument("--submit", action="store_true")
    p.add_argument("--fetch")
    p.add_argument("--replay", type=Path)
    a = p.parse_args()
    if a.fetch:
        need(not (a.case or a.sha or a.submit or a.replay), "unexpected argument")
        fetch(a.tag, a.fetch)
    elif a.replay:
        need(a.case and not (a.sha or a.submit), "unexpected argument")
        r = replay(a.replay, a.case)
        need(r["revision"]["tag"] == a.tag, "wrong tag")
        print(r["tests"], r["ratios"])
        need(all(r["tests"].values()), "physics gate")
    else:
        need(a.sha and a.case, "missing revision or case")
        stage(a.tag, a.case, a.sha, a.submit)
