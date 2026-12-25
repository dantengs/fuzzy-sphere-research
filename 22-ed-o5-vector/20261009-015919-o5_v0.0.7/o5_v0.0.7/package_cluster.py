from pathlib import Path
import hashlib
import json
import tarfile
import uuid

HERE=Path(__file__).resolve().parent
REPO=HERE.parent
TAG='O5IndependentFits_v007_20261009_'+uuid.uuid4().hex[:8]
REMOTE='/nfs/work/researcher/'+TAG
JULIA='/cluster/releases/current/software/julia/1.11.7/bin/julia'
PYTHON='/cluster/releases/current/software/python/3.13.15/bin/python3'
BASE='/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e'
out=HERE/'deployment'/TAG;out.mkdir(parents=True)
files=[]
for version,names in {
 'o5_v0.0.2':['run_so3lver.jl','basis_222.jl','model_222.jl','prepared_action.jl'],
 'o5_v0.0.4':['basis_pruned.jl','threaded_action.jl','couplings.toml','coupling_audit.json'],
 'o5_v0.0.6':['common.jl','worker.jl','ope_worker.jl','observables_222.jl','cached_rectangular.jl','serial_controller.py'],
}.items():files += [REPO/version/name for name in names]
files += [p for p in (REPO/'o5_v0.0.2/runtime').rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts]
files += [p for p in HERE.iterdir() if p.is_file() and p.suffix in ('.py','.jl','.json','.md')]
checks={}
with tarfile.open(out/'source.tar.gz','w:gz') as a:
    for p in sorted(set(files)):
        name='code/'+p.relative_to(REPO).as_posix();a.add(p,arcname=name,recursive=False)
        checks[name]=hashlib.sha256(p.read_bytes()).hexdigest()
(out/'source.sha256').write_text(''.join(f'{sha}  {name}\n' for name,sha in checks.items()),newline='\n')

def header(name,threads,mem,wall,partition='normal'):
    return f'''#!/bin/bash
#SBATCH --job-name={name}
#SBATCH --partition={partition}
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={threads}
#SBATCH --hint=nomultithread
#SBATCH --mem={mem}G
#SBATCH --time={wall}
#SBATCH --output={REMOTE}/slurm-%j.out
#SBATCH --error={REMOTE}/slurm-%j.err
set -euo pipefail
cd '{REMOTE}'
sha256sum --check --quiet source.sha256
export JULIA_DEPOT_PATH='{REMOTE}/depot:{BASE}/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS={threads} OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
'''
def command(n,threads,guard,output,smoke=False):
    return f"srun --cpu-bind=cores '{PYTHON}' code/o5_v0.0.7/fit_driver.py --n {n} --threads {threads} --julia '{JULIA}' --project '{REMOTE}/code/o5_v0.0.2/runtime' --output '{REMOTE}/{output}' --memory-gib {guard} --seconds-per-block {1800 if smoke else 172800} --resume"+(' --smoke' if smoke else '')+'\n'
smoke=header('O5fit007_pre_'+TAG[-8:],4,16,'01:00:00')
smoke+=f"'{PYTHON}' -m unittest discover -s code/o5_v0.0.7 -p 'test_*.py' -v\n"
smoke+=command(6,4,12,'preflight_n6',True)
# Exercise accepted-result replay: the second invocation must spawn no Julia
# workers and verify_smoke still requires exactly nine resource receipts.
smoke+=command(6,4,12,'preflight_n6',True)
smoke+=f"'{PYTHON}' code/o5_v0.0.7/verify_smoke.py preflight_n6\n"
(out/'preflight.sbatch').write_text(smoke,newline='\n')
resources={5:(8,48,40),6:(8,48,40),7:(8,48,40),8:(16,64,56),9:(32,160,140),10:(64,350,320)}
for n,(threads,mem,guard) in resources.items():
    script=header(f'O5fit007_N{n}_'+TAG[-8:],threads,mem,'14-00:00:00' if n>=9 else '7-00:00:00','long' if n>=9 else 'normal')
    script+=command(n,threads,guard,f'results/n{n}')
    script+='sha256sum --check --quiet source.sha256\n'
    (out/f'n{n}.sbatch').write_text(script,newline='\n')
post=header('O5fit007_extrap_'+TAG[-8:],1,2,'00:10:00')
post+=f"'{PYTHON}' code/o5_v0.0.7/extrapolate.py results\n"
(out/'extrapolate.sbatch').write_text(post,newline='\n')
launcher=f'''#!/bin/bash
set -euo pipefail
cd '{REMOTE}'
exec 9>submission.lock
flock -n 9 || exit 2
sha256sum --check --quiet source.sha256
for file in *.sbatch; do bash -n "$file"; done
if [[ ! -s preflight.jobid ]]; then sbatch --parsable preflight.sbatch > preflight.jobid; fi
pre=$(cat preflight.jobid)
[[ "$pre" =~ ^[0-9]+$ ]] || exit 3
echo "PREFLIGHT=$pre"
dependency=''
for n in 5 6 7 8 9 10; do
    if [[ ! -s n$n.jobid ]]; then sbatch --parsable --dependency=afterok:$pre n$n.sbatch > n$n.jobid; fi
    id=$(cat n$n.jobid)
    [[ "$id" =~ ^[0-9]+$ ]] || exit 4
    echo "N$n=$id"
    dependency="$dependency:$id"
done
if [[ ! -s extrapolate.jobid ]]; then sbatch --parsable --dependency=afterany$dependency extrapolate.sbatch > extrapolate.jobid; fi
echo "EXTRAPOLATE=$(cat extrapolate.jobid)"
'''
(out/'submit.sh').write_text(launcher,newline='\n')
info={'tag':TAG,'remote_root':REMOTE,'local_bundle':str(out),'files':len(checks),
      'archive_sha256':hashlib.sha256((out/'source.tar.gz').read_bytes()).hexdigest(),
      'resources':resources,'max_points_per_N':27,'sizes':list(range(5,11))}
(out/'deployment.json').write_text(json.dumps(info,indent=2)+'\n')
(HERE/'deployment/latest.json').write_text(json.dumps(info,indent=2)+'\n')
print(json.dumps(info))
