"""Incremental, append-only deployment for the user-authorized alpha memory runs."""
from pathlib import Path
import json
import os
import shlex
import subprocess
import sys

workspace = Path(__file__).resolve().parent.parent
repo = workspace / "alpha_0.1.0"
step, previous, script, *files = sys.argv[1:]
base = "/nfs/work/researcher/alpha_0.1.0_memory"
dest = f"{base}/{step}"
q = shlex.quote

def run(args):
    return subprocess.check_output(args, text=True, encoding="utf-8").strip()

git = ["git", "-c", f"safe.directory={repo.as_posix()}", "-C", str(repo)]
revision = run([*git, "rev-parse", "HEAD"])
archive = workspace / "review" / f"alpha_{step}_delta.tar"
run([*git, "archive", "--format=tar", "-o", str(archive), "HEAD", *files])
run(["ssh", "-o", "BatchMode=yes", "cluster-example",
     f"mkdir -p {q(dest+'/results')} && cp -a {q(base+'/'+previous+'/code')} {q(dest+'/code')}"])
run(["scp", "-o", "BatchMode=yes", str(archive), f"cluster-example:{dest}/delta.tar"])
command = (
    f"tar -xf {q(dest+'/delta.tar')} -C {q(dest+'/code')} && "
    + (f"cp {q(dest+'/code/cluster/memory_Manifest.toml')} {q(dest+'/code/Manifest.toml')} && " if script.startswith("memory_batch") else "")
    +
    f"printf '%s\\n' {q(revision)} > {q(dest+'/results/revision.txt')} && "
    f"sha256sum {' '.join(q(dest+'/code/'+f) for f in files)} > {q(dest+'/results/source.sha256')} && "
    f"sbatch --parsable "
    + (f"--dependency=afterok:{q(os.environ['ALPHA_DEPENDENCY'])} " if os.environ.get('ALPHA_DEPENDENCY') else "")
    + f"--job-name=alpha-{q(step)} --output={q(dest+'/results/slurm-%j.out')} "
    f"{q(dest+'/code/cluster/'+os.environ.get('ALPHA_BATCH_FILE',('memory_batch.sbatch' if script.startswith('memory_batch') else 'memory_check.sbatch')))} {q(dest+'/code')} {q(script)} "
    f"{q(base+'/m01/fixed/physics.jls')} {q(dest+'/results')}"
)
job = run(["ssh", "-o", "BatchMode=yes", "cluster-example", command])
record = dict(step=step, previous=previous, revision=revision, job=job,
              remote=dest, script=script, changed_files=files)
with (workspace / "review" / "alpha_jobs.jsonl").open("a", encoding="utf-8") as stream:
    stream.write(json.dumps(record, ensure_ascii=False) + "\n")
print(json.dumps(record, ensure_ascii=False))
