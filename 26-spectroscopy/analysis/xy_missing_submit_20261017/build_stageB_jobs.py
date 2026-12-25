"""Create Stage B jobs without changing the already submitted Stage A package."""
from pathlib import Path
import hashlib,json
P=Path(__file__).resolve().parent
R='/nfs/work/researcher/Tcc_XY_Missing_20261017'
B='/nfs/work/researcher/Tcc_v0.0.1_20261011'
common=f'''set -euo pipefail
B={B}
R={R}
source "$B/env.sh"
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_stageB.sha256
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8
run_one() {{
  local N="$1" sector="$2"
  local O3="$B/results/ope3_20261016/N${{N}}"
  if [ "$N" = 10 ]; then O3="$B/results/ope3_20261016/N10_L4"; fi
  if [ "$N" = 11 ]; then O3="$B/results/ope3_20261012/N11"; fi
  mkdir -p "$R/stageB/${{sector}}/N${{N}}"
  (
    flock -n 9 || exit 23
    /usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \\
      "$R/code/xy_half_extend.jl" "$R/inputs/N${{N}}/coverage_run.toml" "$R/stageB/${{sector}}/N${{N}}" "$O3" "$sector" 384
    python3 "$R/code/verify_stageB.py" "$R/stageB/${{sector}}/N${{N}}"
  ) 9>"$R/stageB_${{sector}}_N${{N}}.lock"
}}
'''
def writejob(name,mem,time,body,array=None):
    h=f'''#!/bin/bash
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
    if array:h+=f'#SBATCH --array={array}\n'
    (P/'jobs'/f'{name}.sbatch').write_text(h+common+body+'\nsha256sum -c locked_stageB.sha256\necho STAGEB_JOB_ALL_PASS\n',encoding='utf-8',newline='\n')
writejob('stageB_N5',64,'12:00:00','"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=1 "$R/code/stageB_api_test.jl"\nrun_one 5 half\nrun_one 5 11\n')
writejob('stageB_N6_9',128,'2-00:00:00','run_one "$SLURM_ARRAY_TASK_ID" half\n','6-9%2')
writejob('stageB_N10_11',300,'5-00:00:00','run_one "$SLURM_ARRAY_TASK_ID" half\n','10-11%1')
writejob('stageB_int11_N6_7',128,'2-00:00:00','run_one "$SLURM_ARRAY_TASK_ID" 11\n','6-7%2')
paths=[P/'code'/s for s in ('xy_half_extend.jl','verify_stageB.py','stageB_api_test.jl')]
paths+=list((P/'inputs').rglob('*'))
paths+=list((P/'jobs').glob('stageB*.sbatch'))
manifest={str(p.relative_to(P)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.is_file()}
source=P.parents[1]/'.agent-worktrees'/'Tcc_v021'/'Tcc_v0.0.1'/'src'
for p in sorted(source.glob('*.jl')):
    manifest[f'{B}/code_v027/v027/Tcc_v0.0.1/src/{p.name}']=hashlib.sha256(p.read_bytes()).hexdigest()
(P/'locked_stageB.sha256').write_text(''.join(f'{sha}  {name}\n' for name,sha in manifest.items()),encoding='ascii',newline='\n')
(P/'stageB_package_manifest.json').write_text(json.dumps(dict(remote_root=R,base_commit='232da369f399e6ec09574dc5f1a67df1e6352a6a',files=manifest),indent=2),encoding='utf-8')
print(json.dumps(dict(files=len(manifest),remote=R)))
