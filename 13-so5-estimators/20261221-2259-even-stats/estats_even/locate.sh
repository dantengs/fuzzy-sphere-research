#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=512M
#SBATCH --job-name=E-compare
#SBATCH --output=estats_even/%j.log
#SBATCH --error=estats_even/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
out=estats_even
echo "$1  $out/locate.sha256" | sha256sum --check --quiet
sha256sum --check --quiet "$out/locate.sha256"
source p03/cluster/env.sh
"$py" -B - <<'PY'
from pathlib import Path
import json, math, os
old, new = [json.loads(Path(f).read_text()) for f in
            ["estats/fresh01-43210/blind.json", "estats_even/job-43301/blind.json"]]
differences = []
discrete = []
def compare(x,y,path):
    if isinstance(x,dict):
        for k,v in x.items():
            compare(v,y[k],path+[k])
    elif isinstance(x,float):
        diff = abs(x-y)/max(1.,abs(x))
        differences.append(dict(key="/".join(path),old=x,new=y,err=diff))
    else:
        discrete.append(x==y)
compare(old,new,[])
differences.sort(key=lambda r:r["err"],reverse=True)
categories=dict(S=lambda k:"/S" in k or "/M" in k or "/C" in k,
                J=lambda k:"/J" in k,ratio=lambda k:"/ratio" in k,
                influence=lambda k:k.startswith("influence"),angle=lambda k:"/angle/" in k,
                bias=lambda k:"/abs_bias_over_se" in k,
                nonbias=lambda k:"/abs_bias_over_se" not in k)
def describe(rows):
    return dict(count=len(rows),finite=all(math.isfinite(r["err"]) for r in rows),
                bad=sum(r["err"]>2e-6 for r in rows),max_row=rows[0] if rows else None)
report=dict(all=describe(differences),discrete=len(discrete),discrete_all=all(discrete),
            groups={name:describe([r for r in differences if match(r["key"])]) for name,match in categories.items()},
            failures=[r for r in differences if not math.isfinite(r["err"]) or r["err"]>2e-6])
with open("estats_even/locate-"+os.environ["SLURM_JOB_ID"]+".json","x") as out:
    json.dump(report,out,indent=2,allow_nan=False)
PY
sha256sum --check --quiet "$out/locate.sha256"
sha256sum "$out/locate-$SLURM_JOB_ID.json"
