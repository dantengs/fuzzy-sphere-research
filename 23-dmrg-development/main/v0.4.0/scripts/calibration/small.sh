#!/bin/bash
# Repeat the known-size end-to-end path in three independent working directories.
# Two endpoints share the same stream. The confirmation has a new seed.
set -euo pipefail
umask 077
src=../calibration-n10-01
case "$1" in
    lo) g=.860; seed=1260702 ;;
    hi) g=.862; seed=1260702 ;;
    confirm) g=$(python3 -c 'import json; print(json.load(open("proposal.json"))["root"])'); seed=1270702 ;;
    *) exit 1 ;;
esac
(cd "$src"; sha256sum --quiet -c inputs.sha256)
mkdir "$1"
cp -r "$src"/{a11,batch,run.py,cases.py,pair.py,observe.py,measure.py,timed.py,job.sbatch} "$1/"
cd "$1"
mkdir logs
python3 - "$src" "$g" "$seed" <<'PY'
import json, sys
from pathlib import Path
cfg = json.loads((Path("..")/sys.argv[1]/"blind_N6.json").read_text())
g = float(sys.argv[2])
assert cfg["N"] == 6 and .860 <= g <= .862
cfg.update(seed=int(sys.argv[3]),g=g)
Path("blind_N6.json").write_text(json.dumps(cfg,indent=1))
PY
find a11 batch -type f -print |LC_ALL=C sort |xargs sha256sum >inputs.sha256
sha256sum *.py *.json job.sbatch >>inputs.sha256
export PYTHONPATH="$PWD:$PWD/a11/v0.3.0" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/work/example/dqcp_dmrg/venv_block2/bin/python -B cases.py pilot
for role in pair current stress; do
    cores=2
    if [[ $role == pair ]];then cores=4;fi
    depend=()
    if [[ $1 == hi ]];then
        prior=$(cat "../lo/logs/$role.job")
        depend=("--dependency=afterok:$prior" --kill-on-invalid-dep=yes)
    fi
    id=$(sbatch --parsable --nodelist=epyc7j13-256-1 --cpus-per-task=$cores --mem=3G \
         "${depend[@]}" -J "gs6-$1-$role" job.sbatch pilot "$role")
    echo "$id" > "logs/$role.job"
    echo "$(date -Iseconds) $id $1 $role $cores" |tee -a ../submissions
done
