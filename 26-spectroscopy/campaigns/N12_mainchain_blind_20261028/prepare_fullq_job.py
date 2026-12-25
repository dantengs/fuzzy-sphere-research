"""Prepare, but do not upload or submit, the missing mainchain fullQ step."""
from pathlib import Path
import shutil,hashlib,json
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent.parent/'fuzzy sphere计算优化/analysis/N12_Lle3_preliminary_20261025/01_cluster_records/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024'
source=OLD/'xy_full_sources_sectors.jl'
job=ROOT/'fullq_job';job.mkdir(exist_ok=True)
shutil.copy2(source,job/source.name)
receipts=json.loads((ROOT/'metadata_receipt.json').read_text(encoding='utf-8'))['sha256']
parity_sha=receipts['parity_20261013/N12/parity_kk.csv']
config_sha=receipts['supp_v0116_20261012/N12/coverage_run.toml']
script_sha=hashlib.sha256(source.read_bytes()).hexdigest()
tree_sha='5da4202f25c0137fc4a98d9849ed3560fc7f104823c5c5f037b59a4a0d675dd6'
(job/'check_source_tree.jl').write_text('using SHA\ninclude(ENV["TCC_XY_TCC_SOURCE"])\nusing .Tcc\ngot=Tcc.tree_digest(dirname(ENV["TCC_XY_TCC_SOURCE"]))\ngot==ENV["TCC_EXPECTED_TREE_SHA"] || error("frozen Tcc source-tree mismatch")\nprintln("SOURCE_TREE_PASS ",got)\n',encoding='utf-8',newline='\n')
text=f'''#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread
#SBATCH --exclusive --mem=350G
#SBATCH --constraint=epyc9755
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --job-name=N12_main_fullQ
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_mainchain_blind_20261028/fullq-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$B/review/n12_mainchain_blind_20261028
R=$B/results/supp_v0116_20261012/N12
PARITY=$B/results/parity_20261013/N12/parity_kk.csv
OUT=$B/results/fullQ_mainchain_20261028
exec 9>"$P/fullq.writer.lock"
flock -n 9 || {{ echo FAIL_OTHER_WRITER; exit 1; }}
test ! -e "$OUT/N12" || {{ echo FAIL_NEW_OUTPUT_REQUIRED; exit 1; }}
test "$(sha256sum "$PARITY" | cut -d' ' -f1)" = "{parity_sha}"
test "$(sha256sum "$R/coverage_run.toml" | cut -d' ' -f1)" = "{config_sha}"
test "$(sha256sum "$P/xy_full_sources_sectors.jl" | cut -d' ' -f1)" = "{script_sha}"
source "$B/env.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = "232da369f399e6ec09574dc5f1a67df1e6352a6a"
export TCC_XY_TCC_SOURCE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export TCC_EXPECTED_TREE_SHA='{tree_sha}'
export TCC_XY_WORKERS=64 TCC_XY_IMAGE_BYTES=4e9 TCC_XY_SECTORS='0,1;0,2;0,0'
echo "MAINCHAIN_FULLQ_START $(date -Is) source=3889 parity=3675"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=1 "$P/check_source_tree.jl"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$P/xy_full_sources_sectors.jl" --self-test
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \\
 "$P/xy_full_sources_sectors.jl" "$R/coverage_run.toml" "$OUT" "$PARITY" 3 \\
 > "$P/fullq-$SLURM_JOB_ID.log" 2>&1
grep -E 'FULLQ_(EDGE|DONE)|Elapsed|Maximum resident' "$P/fullq-$SLURM_JOB_ID.log"
echo "JOB_ALL_PASS $(date -Is)"
'''
(job/'fullq_mainchain.sbatch').write_text(text,encoding='utf-8',newline='\n')
plan={'status':'prepared_not_submitted','threads':64,'slurm_memory':'350G','wall_limit_hours':12,
 'planning_runtime_hours':'about1-2 based on old shadow fullQ 1h09m; new L3 edges may increase cost',
 'old_measured_peak_GiB':97,'scope':'integer fullQ only; no eigensolve, no new parity, no half-KK',
 'run':'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12',
 'parity_job':3675,'output':'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/fullQ_mainchain_20261028/N12',
 'writes':'new review/log/derived-fullQ directories only; run and existing outputs remain read-only',
 'source_script_sha256':script_sha,'parity_sha256':parity_sha,'config_sha256':config_sha,'expected_source_tree_sha256':tree_sha,
 'user_scope_decision_pending':False,'user_scope_decision':'spectrum_only_do_not_submit',
 'execution_authorized':False}
(job/'PLAN.json').write_text(json.dumps(plan,ensure_ascii=False,indent=2),encoding='utf-8')
print('Prepared fullQ job only; not uploaded/submitted')
