#!/usr/bin/env bash
# Local DRY_RUN is safe. Actual sbatch invocation is exclusively user controlled.
set -euo pipefail
SRC_V4="${PQMC_WORKDIR_V4:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal}"
SRC_V3="${PQMC_WORKDIR_V3:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal_v3}"
PY="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
exec "${PY}" - "${SRC_V4}" "${SRC_V3}" "${PY}" "$@" <<'PY'
from __future__ import annotations
import argparse
import atexit
import datetime
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

v4, v3, python = sys.argv[1:4]
v4, v3 = Path(v4).resolve(), Path(v3).resolve()
parser = argparse.ArgumentParser(description='Frozen fixed-g DeltaS scan. No compilation or reference reads.')
parser.add_argument('--out-dir', default=os.environ.get('PQMC_OUT_DIR', str(v4/'campaigns/delta_s_scan_20261207')))
parser.add_argument('--smoke', action='store_true')
args = parser.parse_args(sys.argv[4:])
sys.path.insert(0, str(v4))
from cluster.run_cpp_delta_s_scan import guard_output
out = guard_output(args.out_dir)
dry = os.environ.get('DRY_RUN', '0') == '1'

required = ['cluster/run_cpp_delta_s_scan.py', 'cluster/delta_s_design.py',
    'cluster/delta_s_chain_data.py', 'cluster/analyze_delta_s_scan.py',
    'cluster/run_cpp_high_rank_spectrum.py', 'cluster/analyze_fss_phase_a.py',
    'cluster/run_cpp_fss_phase_a.py',
    'cluster/analyze_fss_core_therm.py', 'cluster/fss_step1_windows.py',
    'cluster/fss_g_cal_analysis.py', 'cluster/analyze_fss_phase_a2.py']
# The entire Python sampling/analysis implementation must match on both ISAs.
# Test source files are included harmlessly; no data directories are traversed.
for directory in ('cpp_cpu', 'so5_sphere_qmc'):
    required.extend(str(p.relative_to(v4)).replace('\\', '/') for p in sorted((v4/directory).glob('*.py')))
hashes = {}
for relative in sorted(set(required)):
    paths = [base/relative for base in (v4, v3)]
    if any(not p.is_file() for p in paths):
        parser.error('missing synchronized Python file: '+relative)
    digests = [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
    if digests[0] != digests[1]:
        parser.error('v4/v3 Python SHA-256 mismatch: '+relative)
    hashes[relative] = digests[0]
native = {}
for arch, base in (('v4', v4), ('v3', v3)):
    path = base/'cpp_cpu/libdqcp_cpu.so'
    if not path.is_file():
        parser.error('missing frozen library: '+str(path))
    native[arch] = {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}

out.mkdir(parents=True, exist_ok=True)
lock = out/'.delta_s_submission.lock'
try:
    fd = os.open(str(lock), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
except FileExistsError:
    parser.error('submission lock exists; inspect ownership before retrying')
with os.fdopen(fd, 'w') as stream:
    json.dump({'pid': os.getpid(), 'dry_run': dry}, stream)
def unlock():
    try:
        lock.unlink()
    except FileNotFoundError:
        pass
atexit.register(unlock)
receipt_path = out/'submission_receipt.json'
if receipt_path.exists() and json.loads(receipt_path.read_text(encoding='utf-8')).get('dry_run') is not True:
    parser.error('existing real submission receipt; refusing duplicate submission')
(out/'logs').mkdir(exist_ok=True)
plan_cmd = [python, '-B', str(v4/'cluster/run_cpp_delta_s_scan.py'), '--write-plan', str(out/'delta_s_plan.json')]
if args.smoke:
    plan_cmd.append('--smoke')
subprocess.run(plan_cmd, check=True, cwd=str(v4))
plan = json.loads((out/'delta_s_plan.json').read_text(encoding='utf-8'))
tasks = plan['tasks']
if not args.smoke and len(tasks) != 70:
    parser.error('production plan must contain exactly 70 tasks')
def cost(s):
    r = s.get('resource', {})
    return 60.*r.get('time', {}).get('nominal_hours', 0.)
tasks.sort(key=lambda s: (-cost(s), -s['n'], s['task_id']))
receipt = {'schema': 1, 'campaign': 'delta_s_scan_20261207', 'dry_run': dry,
    'created_at': datetime.datetime.now().astimezone().isoformat(), 'out_dir': str(out),
    'workdir_v4': str(v4), 'workdir_v3': str(v3), 'python': python,
    'python_files_sha256': hashes, 'frozen_native': native, 'task_count': len(tasks),
    'resource_plan': plan['resource_plan'], 'jobs': [], 'analysis_job': None,
    'submission_errors': [], 'status': 'submitting',
    'environment': {'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1',
        'MKL_NUM_THREADS': '1', 'NUMEXPR_NUM_THREADS': '1', 'PYTHONDONTWRITEBYTECODE': '1',
        'LD_LIBRARY_PATH': {a: str(b/'cpp_cpu/runtime_libs')+':'+str(b/'cpp_cpu')+':'+os.environ.get('LD_LIBRARY_PATH', '')
                           for a, b in (('v4', v4), ('v3', v3))}}}
commands = ['#!/usr/bin/env bash', 'set -euo pipefail', '# DRY_RUN='+str(int(dry))]
def atomic(path, value):
    tmp = path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    tmp.replace(path)
def save():
    atomic(receipt_path, receipt)
    path = out/'submission_commands.sh'
    tmp = path.with_name(path.name+'.tmp')
    with tmp.open('w', encoding='utf-8', newline='\n') as stream:
        stream.write('\n'.join(commands)+'\n')
    tmp.replace(path)
def wrapped(base, argv, label):
    q = shlex.quote
    library_path = str(base/'cpp_cpu/runtime_libs')+':'+str(base/'cpp_cpu')+':'+os.environ.get('LD_LIBRARY_PATH', '')
    return ('set -eu\ncd '+q(str(base))+'\n'
        'export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg\n'
        'export LD_LIBRARY_PATH='+q(library_path)+'\n'
        'if [ -n "${SLURM_JOB_ID:-}" ]; then printf "%s job=%s node=%s LD_LIBRARY_PATH=%s\\n" '
        +q(label)+' "${SLURM_JOB_ID}" "$(hostname)" "$LD_LIBRARY_PATH" >&2; fi\n'
        'exec '+shlex.join(argv))
def submit(command, dry_id):
    commands.append(shlex.join(command))
    save()
    if dry:
        return dry_id
    answer = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE).stdout.strip()
    jid = answer.split(';', 1)[0]
    if not jid.isdigit():
        raise RuntimeError('invalid sbatch --parsable response: '+repr(answer))
    return jid
save()
try:
    for spec in tasks:
        base = v3 if spec['arch'] == 'v3' else v4
        argv = [python, '-B', '-u', 'cluster/run_cpp_delta_s_scan.py', '--out-dir', str(out), '--task-id', spec['task_id']]
        if args.smoke:
            argv.append('--smoke')
        command = ['sbatch', '--parsable', '--partition=normal', '--nodes=1', '--ntasks=1',
            '--constraint='+spec['constraint'], '--cpus-per-task='+str(spec['slurm_cpus']),
            '--threads-per-core=1', '--hint=nomultithread', '--mem='+spec['slurm_mem'],
            '--time='+spec['slurm_time'], '--job-name='+spec['task_id'],
            '--output='+str(out/'logs/%j_%x.out'), '--error='+str(out/'logs/%j_%x.err'),
            '--wrap='+wrapped(base, argv, 'delta_s '+spec['task_id']+' arch='+spec['arch'])]
        jid = submit(command, 'DRY_%03d' % (len(receipt['jobs'])+1))
        receipt['jobs'].append({'job_id': jid, 'task_id': spec['task_id'], 'arch': spec['arch'],
            'cfg': spec['cfg'], 'resource': spec['resource'], 'command': command})
        save()
        print(jid+';'+spec['task_id']+';'+spec['arch'], flush=True)
except Exception as exc:
    receipt['submission_errors'].append({'task_id': spec['task_id'], 'error': str(exc),
        'scheduler_acceptance': 'unconfirmed; inspect Slurm before retry'})
finally:
    ids = [j['job_id'] for j in receipt['jobs']]
    if ids:
        dependency = 'afterany:'+':'.join(ids)
        argv = [python, '-B', '-u', 'cluster/analyze_delta_s_scan.py', '--out-dir', str(out)]
        command = ['sbatch', '--parsable', '--partition=normal', '--nodes=1', '--ntasks=1',
            '--cpus-per-task=4', '--mem=32G', '--time=1-00:00:00', '--dependency='+dependency,
            '--job-name=delta_s_analysis', '--output='+str(out/'logs/%j_analysis.out'),
            '--error='+str(out/'logs/%j_analysis.err'), '--wrap='+wrapped(v4, argv, 'delta_s analysis')]
        try:
            jid = submit(command, 'DRY_ANALYSIS')
            receipt['analysis_job'] = {'job_id': jid, 'dependency': dependency, 'command': command}
        except Exception as exc:
            receipt['submission_errors'].append({'stage': 'analysis_submission', 'error': str(exc)})
    receipt['status'] = 'submission_failed' if receipt['submission_errors'] else 'dry_run' if dry else 'submitted'
    save()
if receipt['submission_errors']:
    raise SystemExit(1)
print('receipt='+str(receipt_path), file=sys.stderr)
PY
