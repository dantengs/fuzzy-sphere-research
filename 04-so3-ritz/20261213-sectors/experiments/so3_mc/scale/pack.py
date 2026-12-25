"""Export a fixed Git allowlist. No Git history, previous run or data directories."""
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
from hashlib import sha256

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MC = "experiments/so3_mc/"
LIB = "reference/dqcp_v2/"
BASE = "198e9bc7871d9e6eb22424284ec2bd0324bbcd62"


def git(*args):
    return subprocess.check_output(["git", "--no-replace-objects", "-C", str(ROOT), *args])


def export(target):
    head = git("rev-parse", "HEAD").decode().strip()
    if git("branch", "--show-current").strip() != b"codex/fuzzy-sphere-so3-mc":
        raise ValueError("branch")
    paths = [MC+p for p in ("states.py", "walk.py", "sample.py", "fields.py", "analyse.py", "reference.py",
                            "plan.md", "plan.json", "blind.py")]
    paths += [LIB+p for p in ("model.py", "propagator.py",
                                "ed.py", "operators.py")]
    files = {}
    for p in paths + [MC+"scale/"+f for f in ("pack.py", "run.py", "mc_job.py", "native.py", "batch.sh", "round.json", "protocol.md")]:
        data = git("cat-file", "blob", head+":"+p)
        if (ROOT/p).read_bytes() != data or (p in paths and git("cat-file", "blob", BASE+":"+p) != data):
            raise ValueError("changed input "+p)
        files[p] = data
    manifest = dict(base=BASE, commit=head, files={p: sha256(b).hexdigest() for p, b in files.items()})
    files["manifest.json"] = (json.dumps(manifest, sort_keys=True)+"\n").encode()
    target.parent.mkdir(exist_ok=True, parents=True)
    with tarfile.open(target, "x") as archive:
        for path, data in files.items():
            member = tarfile.TarInfo(path)
            member.size = len(data)
            member.mode = 0o600
            archive.addfile(member, io.BytesIO(data))
    print("COMMIT", head, "MANIFEST", sha256(files["manifest.json"]).hexdigest(),
          "TAR", sha256(target.read_bytes()).hexdigest())


if __name__ == "__main__":
    export(Path(sys.argv[1]))
