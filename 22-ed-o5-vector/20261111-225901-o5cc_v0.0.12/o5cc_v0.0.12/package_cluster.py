"""o5cc_v0.0.12: cluster bundle for the wide coupling scan (scan.jl), epyc7j13-256-[1-2] only.

The frozen o5_v0.0.7 driver (require_epyc9755=True) is not used: scan.jl is a single Julia process
per N, pinned by Slurm (--nodelist, --cpu-bind=cores).  One sbatch per config file in configs/
whose name starts with the given prefix; nothing is submitted here.
python package_cluster.py OUTDIR PREFIX [TAG]
"""
from pathlib import Path
import hashlib, json, sys, tarfile, uuid

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
PREFIX = sys.argv[2]
TAG = sys.argv[3] if len(sys.argv) > 3 else 'O5cc_v0012_' + uuid.uuid4().hex[:8]
REMOTE = '/nfs/work/researcher/o5_vector_fuzzy_sphere/common_coupling/' + TAG
JULIA = '/cluster/releases/current/software/julia/1.11.7/bin/julia'
DEPOT = ('/nfs/work/researcher/O5cc_v0011_49b839ee/depot:/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/depot:'
         '/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:'
         '/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot')
out = Path(sys.argv[1]) / TAG; out.mkdir(parents=True, exist_ok=True)
files = []
for version, names in {
    'o5_v0.0.2': ['run_so3lver.jl', 'basis_222.jl', 'model_222.jl', 'prepared_action.jl'],
    'o5_v0.0.4': ['basis_pruned.jl', 'threaded_action.jl', 'couplings.toml', 'coupling_audit.json'],
    'o5_v0.0.6': ['common.jl', 'worker.jl', 'ope_worker.jl', 'observables_222.jl', 'cached_rectangular.jl', 'serial_controller.py'],
    'o5_v0.0.7': ['dimensions.json', 'objective.py'],
    'o5cc_v0.0.1': ['common_cc.jl', 'symmetry.jl', 'xhalf.jl', 'streaming.jl', 'zeroweight.jl'],
    'o5cc_v0.0.10': ['root_c2.jl'],
    'o5cc_v0.0.11': ['worker.jl'],
}.items():
    files += [REPO / version / n for n in names]
files += [p for p in (REPO / 'o5_v0.0.2/runtime').rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts]
files += [p for p in HERE.iterdir() if p.is_file() and p.suffix in ('.py', '.jl', '.md') or p.name == 'VERSION']
files += sorted((HERE / 'configs').glob('*.toml'))
checks = {}
with tarfile.open(out / 'source.tar.gz', 'w:gz') as a:
    for p in sorted(set(files)):
        name = 'code/' + p.relative_to(REPO).as_posix(); a.add(p, arcname=name, recursive=False)
        checks[name] = hashlib.sha256(p.read_bytes()).hexdigest()
(out / 'source.sha256').write_text(''.join(f'{s}  {n}\n' for n, s in checks.items()), newline='\n')

jobs = []
for i, cfg in enumerate(sorted((HERE / 'configs').glob(PREFIX + '*.toml'))):
    text = cfg.read_text()
    threads = int(next(l.split('=')[1] for l in text.splitlines() if l.startswith('threads')))
    node = next(l.split('=')[1].strip().strip('"') for l in text.splitlines() if l.startswith('slurm_node'))
    if node not in ('epyc7j13-256-1', 'epyc7j13-256-2'):
        raise SystemExit(f'{cfg.name}: only epyc7j13-256-1/2 are authorised')
    mem = int(next((l.split('=')[1] for l in text.splitlines() if l.startswith('slurm_mem_gib')), '200'))
    name = cfg.stem
    s = f'''#!/bin/bash
#SBATCH --job-name=O5cc12_{name}
#SBATCH --partition=normal
#SBATCH --nodelist={node}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={threads}
#SBATCH --hint=nomultithread
#SBATCH --mem={mem}G
#SBATCH --time=2-00:00:00
#SBATCH --output={REMOTE}/logs/{name}-%j.out
#SBATCH --error={REMOTE}/logs/{name}-%j.err
set -euo pipefail
cd '{REMOTE}'
sha256sum --check --quiet source.sha256
lscpu | egrep 'Model name|^CPU\\(s\\)|Thread|Socket' ; hostname; date
export JULIA_DEPOT_PATH='{DEPOT}'
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS={threads} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
test ! -e 'results/{name}/scan_summary.json'
mkdir -p results/{name}
srun --cpu-bind=cores '{JULIA}' --startup-file=no --compiled-modules=no --threads={threads} \\
  --project='{REMOTE}/code/o5_v0.0.2/runtime' code/o5cc_v0.0.12/scan.jl code/o5cc_v0.0.12/configs/{name}.toml results/{name}
date
'''
    (out / f'{name}.sbatch').write_text(s, newline='\n'); jobs.append((name, node))
submit = f'''#!/bin/bash
set -euo pipefail
cd '{REMOTE}'
mkdir -p logs results
tar -xzf source.tar.gz
sha256sum --check --quiet source.sha256
for f in *.sbatch; do bash -n "$f"; done
''' + ''.join(f'echo "{n}=$(sbatch --parsable {n}.sbatch)"\n' for n, _ in jobs)
(out / 'submit.sh').write_text(submit, newline='\n')
info = {'tag': TAG, 'remote_root': REMOTE, 'files': len(checks), 'jobs': jobs,
        'archive_sha256': hashlib.sha256((out / 'source.tar.gz').read_bytes()).hexdigest()}
(out / 'deployment.json').write_text(json.dumps(info, indent=2) + '\n')
print(json.dumps(info))
