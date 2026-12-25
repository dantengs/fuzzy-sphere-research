"""Compare the whole dedicated run directory with the local committed records."""
from pathlib import Path
from hashlib import sha256
import json
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dispatch as d


REMOTE = r"""
from pathlib import Path
from hashlib import sha256
import json, re


def digest(p):
    assert p.is_file() and not p.is_symlink()
    return sha256(p.read_bytes()).hexdigest()


rows = {}
for stage in sorted(Path.cwd().iterdir()):
    assert stage.is_dir() and not stage.is_symlink()
    assert re.fullmatch('[a-z][a-z0-9_]{0,30}', stage.name)
    assert (stage/"submit-once").is_file()
    base = stage/"scratch"/"so3_blind"
    jobs = (stage/"submitted.ids").read_text().splitlines()
    ids = dict(x.split() for x in jobs)
    assert (base/"_keys").is_dir() and not (base/"_keys").is_symlink()
    assert len(ids) == len(jobs) and (set(ids)|{"_keys"}) == {p.name for p in base.iterdir()}
    states = {}
    for k, job in ids.items():
        assert job.isdigit() and re.fullmatch('[a-z][a-z0-9_]{0,30}',k)
        root = base/k
        assert root.is_dir() and not root.is_symlink()
        states[k] = dict(id=int(job),started=(root/"STARTED").exists(),
                         flags=[item for item in ("EXPOSED","QUARANTINED","released")
                                if (root/item).exists()],
                         private=bool(list(root.glob(".private-*"))),
                         receipt=digest(root/"receipt.json"),freeze=digest(root/"freeze.json"),
                         verified=(root/"VERIFIED").read_text().strip() if (root/"VERIFIED").is_file() else None)
    rows[stage.name] = dict(manifest=digest(stage/"manifest.json"),jobs=states)
print(json.dumps(rows))
"""


def check(*, snapshot=False):
    d.require(sys.flags.isolated and __debug__)
    command = ("set -eu; umask 077; cd "+d.PARENT+
               "; ulimit -c 0; ulimit -v 262144; nice -n 19 timeout 30s /usr/bin/python3 -B -I -S -")
    p = subprocess.run(["ssh", *d.SSH, d.TARGET, command], cwd=d.ROOT, capture_output=True,
                       input=REMOTE.encode(), timeout=50, check=True)
    rows = json.loads(p.stdout)
    stages = {f.stem for f in (HERE/"stages").glob("*.json")}
    records = {f.stem for f in (HERE/"records").glob("*.json")}
    local = {f.parent.name for f in d.SCRATCH.glob("*/manifest.json")}
    d.require(set(rows) == stages == records == local)
    seen, attempts = set(), []
    for stage, row in rows.items():
        d.require(re.fullmatch(r"[a-z][a-z0-9_]{0,30}",stage))
        d.require(set(row) == {"jobs","manifest"})
        rec = d.read(HERE/"records"/(stage+".json"))
        d.require(set(row["jobs"]) == set(rec["jobs"]))
        d.require(row["manifest"] == rec["manifest"])
        d.require(rec["directory"] == d.PARENT+"/"+stage)
        for label, item in row["jobs"].items():
            d.require(set(item) == {"id","started","flags","private","receipt","freeze","verified"})
            d.require(item["started"] is True and item["flags"] == [] and item["private"] is False)
            task = rec["jobs"][label]
            d.require(task["state"] == "COMPLETED" and task["exit_code"] == "0:0")
            d.require(item["id"] == task["id"] and item["id"] not in seen)
            d.require(item["receipt"] == task["receipt"] == item["verified"])
            d.require(item["freeze"] == task["freeze"])
            d.require(item["started"] and not item["flags"] and not item["private"])
            attempts.append([stage, label, task["id"], task["receipt"]])
            seen.add(item["id"])
    summary = dict(directory=d.PARENT, stages=len(stages), jobs=len(seen), attempts=sorted(attempts),
                   scope="dedicated campaign, existing directories and recorded submissions only")
    return (summary, rows) if snapshot else summary


if __name__ == "__main__":
    try:
        info = check()
        path = HERE/"inventory.json"
        if path.exists():
            d.require(d.read(path) == info)
        else:
            d.write(path, info)
    except BaseException:
        sys.exit("INVENTORY REVIEW REQUIRED")
    print("VERIFIED DIRECTORY", info["stages"], "STAGES", info["jobs"], "JOBS")
