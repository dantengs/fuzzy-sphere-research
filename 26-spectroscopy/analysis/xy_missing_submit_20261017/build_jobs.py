"""Create isolated Slurm jobs. Does not submit or monitor."""
from pathlib import Path
import hashlib,json,shutil
P=Path(__file__).resolve().parent
R='/nfs/work/researcher/Tcc_XY_Missing_20261017'
B='/nfs/work/researcher/Tcc_v0.0.1_20261011'
release=P.parent/'xy_ope_final_20261017'
for sub in ('jobs','inputs'):
    (P/sub).mkdir(exist_ok=True)
for n in range(5,12):
    dest=P/'inputs'/f'N{n}'
    dest.mkdir(exist_ok=True)
    for name in ('coverage_run.toml','parity_kk.csv','xy_blocks_raw.csv'):
        shutil.copy2(release/'inputs'/f'N{n}'/name,dest/name)
common=f'''set -euo pipefail
B={B}
R={R}
source "$B/env.sh"
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_inputs.sha256
export TCC_XY_TCC_SOURCE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export TCC_XY_WORKERS=64
export OPENBLAS_NUM_THREADS=1
'''
def writejob(name,mem,time,body,array=None):
    head=f'''#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --mem={mem}G
#SBATCH --time={time}
#SBATCH --job-name=XYmiss_{name}
#SBATCH --output={R}/logs/{name}-%A_%a.out
'''
    if array: head+=f'#SBATCH --array={array}\n'
    (P/'jobs'/f'{name}.sbatch').write_text(head+common+body,encoding='utf-8',newline='\n')
stageA='''exec 9>"$R/fullQ_N${N}.lock"
flock -n 9 || exit 23
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$R/code/xy_full_sources.jl" --self-test
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \\
  "$R/code/xy_full_sources.jl" "$R/inputs/N${N}/coverage_run.toml" "$R/fullQ" "$R/inputs/N${N}/parity_kk.csv" 4
python3 "$R/code/verify_full_sources.py" "$R/fullQ/N${N}/xy_blocks_raw.csv" "$R/inputs/N${N}/xy_blocks_raw.csv"
sha256sum -c locked_inputs.sha256
echo "XY_FULLQ_ALL_PASS N=$N job=$SLURM_JOB_ID"
'''
writejob('fullQ_N5',64,'12:00:00','N=5\n'+stageA)
writejob('fullQ_N6_9',128,'1-00:00:00','N=$SLURM_ARRAY_TASK_ID\n'+stageA,'6-9%2')
writejob('fullQ_N10_11',300,'2-00:00:00','N=$SLURM_ARRAY_TASK_ID\n'+stageA,'10-11%1')
paths=sorted([p for d in ('code','inputs','jobs') for p in (P/d).rglob('*') if p.is_file()])
manifest={str(p.relative_to(P)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
source=P.parents[1]/'.agent-worktrees'/'Tcc_v021'/'Tcc_v0.0.1'/'src'
assert source.is_dir()
for p in sorted(source.glob('*.jl')):
    manifest[f'{B}/code_v027/v027/Tcc_v0.0.1/src/{p.name}']=hashlib.sha256(p.read_bytes()).hexdigest()
(P/'locked_inputs.sha256').write_text(''.join(f'{sha}  {name}\n' for name,sha in manifest.items()),encoding='ascii',newline='\n')
(P/'package_manifest.json').write_text(json.dumps(dict(remote_root=R,base_commit='232da369f399e6ec09574dc5f1a67df1e6352a6a',files=manifest),indent=2),encoding='utf-8')
print(json.dumps(dict(files=len(paths),root=str(P),remote=R)))
