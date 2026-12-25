"""o5cc_v0.0.11: cluster bundle for the o5_v0.0.7 fit driver with the o5cc worker.

Jobs (EPYC9755): preflight = o5_v0.0.7 unit tests + N6 smoke (one point, nine channels) through
o5cc_v0.0.11/fit_driver.py, replayed once (no new Julia worker), then o5_v0.0.7/verify_smoke.py,
which checks the historic N6 objective values; n10smoke = the same one-point nine-channel batch at N10
(timing/memory against the o5_v0.0.7 worker).  Production n5..n10 sbatch files are written but not
submitted by submit.sh (that is a separate decision).
python3 package_cluster.py OUTDIR
"""
from pathlib import Path
import hashlib, json, sys, tarfile, uuid

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
TAG = 'O5cc_v0011_' + uuid.uuid4().hex[:8]
REMOTE = '/nfs/work/researcher/' + TAG
JULIA = '/cluster/releases/current/software/julia/1.11.7/bin/julia'
PYTHON = '/cluster/releases/current/software/python/3.13.15/bin/python3'
BASE = '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e'
out = Path(sys.argv[1]) / TAG; out.mkdir(parents=True)
files = []
for version, names in {
    'o5_v0.0.2': ['run_so3lver.jl', 'basis_222.jl', 'model_222.jl', 'prepared_action.jl', 'expected_dimensions.toml', 'parent_dimensions.toml'],
    'o5_v0.0.4': ['basis_pruned.jl', 'threaded_action.jl', 'couplings.toml', 'coupling_audit.json'],
    'o5_v0.0.6': ['common.jl', 'worker.jl', 'ope_worker.jl', 'observables_222.jl', 'cached_rectangular.jl', 'serial_controller.py'],
    'o5cc_v0.0.1': ['common_cc.jl', 'symmetry.jl', 'xhalf.jl', 'streaming.jl', 'zeroweight.jl'],
    'o5cc_v0.0.10': ['root_c2.jl'],
}.items():
    files += [REPO / version / n for n in names]
files += [p for p in (REPO / 'o5_v0.0.2/runtime').rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts]
files += [p for p in (REPO / 'o5_v0.0.7').iterdir() if p.is_file() and p.suffix in ('.py', '.jl', '.json', '.md')]
files += [p for p in HERE.iterdir() if p.is_file() and p.suffix in ('.py', '.jl', '.json', '.md')]
checks = {}
with tarfile.open(out / 'source.tar.gz', 'w:gz') as a:
    for p in sorted(set(files)):
        name = 'code/' + p.relative_to(REPO).as_posix(); a.add(p, arcname=name, recursive=False)
        checks[name] = hashlib.sha256(p.read_bytes()).hexdigest()
(out / 'source.sha256').write_text(''.join(f'{s}  {n}\n' for n, s in checks.items()), newline='\n')

def header(name, threads, mem, wall, partition='normal'):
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

def command(n, threads, guard, output, smoke=False, seconds=None):
    return (f"srun --cpu-bind=cores '{PYTHON}' code/o5cc_v0.0.11/fit_driver.py --n {n} --threads {threads} --julia '{JULIA}' "
            f"--project '{REMOTE}/code/o5_v0.0.2/runtime' --output '{REMOTE}/{output}' --memory-gib {guard} "
            f"--seconds-per-block {seconds or (1800 if smoke else 172800)} --resume" + (' --smoke' if smoke else '') + '\n')

pre = header('O5cc11_pre_' + TAG[-8:], 4, 16, '01:00:00')
pre += f"'{PYTHON}' -m unittest discover -s code/o5_v0.0.7 -p 'test_*.py' -v\n"
pre += command(6, 4, 12, 'preflight_n6', True) + command(6, 4, 12, 'preflight_n6', True)
pre += f"'{PYTHON}' code/o5_v0.0.7/verify_smoke.py preflight_n6\n"
(out / 'preflight.sbatch').write_text(pre, newline='\n')
n10 = header('O5cc11_n10smoke_' + TAG[-8:], 64, 200, '1-00:00:00') + command(10, 64, 180, 'smoke_n10', True, seconds=7200)   # N10 channels take up to ~30 min
(out / 'n10smoke.sbatch').write_text(n10, newline='\n')
resources = {5: (8, 48, 40), 6: (8, 48, 40), 7: (8, 48, 40), 8: (16, 64, 56), 9: (32, 96, 80), 10: (64, 200, 180)}
for n, (threads, mem, guard) in resources.items():
    s = header(f'O5cc11_N{n}_' + TAG[-8:], threads, mem, '14-00:00:00' if n >= 9 else '7-00:00:00', 'long' if n >= 9 else 'normal')
    (out / f'n{n}.sbatch').write_text(s + command(n, threads, guard, f'results/n{n}'), newline='\n')
submit = f'''#!/bin/bash
set -euo pipefail
cd '{REMOTE}'
tar -xzf source.tar.gz
sha256sum --check --quiet source.sha256
for f in *.sbatch; do bash -n "$f"; done
pre=$(sbatch --parsable preflight.sbatch); echo "PREFLIGHT=$pre"
n10=$(sbatch --parsable --dependency=afterok:$pre n10smoke.sbatch); echo "N10SMOKE=$n10"
'''
(out / 'submit.sh').write_text(submit, newline='\n')
info = {'tag': TAG, 'remote_root': REMOTE, 'files': len(checks),
        'archive_sha256': hashlib.sha256((out / 'source.tar.gz').read_bytes()).hexdigest()}
(out / 'deployment.json').write_text(json.dumps(info, indent=2) + '\n')
print(json.dumps(info))
