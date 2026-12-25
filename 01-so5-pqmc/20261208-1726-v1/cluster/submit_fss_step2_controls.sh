#!/usr/bin/env bash
# New matched controls only. No historical checkpoint or native binary is changed.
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

v4, v3, python = map(str, sys.argv[1:4])
parser = argparse.ArgumentParser(description='Submit the fixed matched Step 2 controls, never a grid scan.')
parser.add_argument('--out-dir', default=os.environ.get('PQMC_STEP2_OUT', str(Path(v4)/'campaigns/fss_step2_controls_20261207')))
parser.add_argument('--step1-report', default=os.environ.get('PQMC_STEP1_REPORT', str(Path(v4)/'results/step1_audit_20261207_v2/step1_audit_report.json')))
parser.add_argument('--smoke-only', action='store_true')
args = parser.parse_args(sys.argv[4:])
dry = os.environ.get('DRY_RUN', '0') == '1'
v4, v3 = Path(v4).resolve(), Path(v3).resolve()
out, source = Path(args.out_dir).resolve(), Path(args.step1_report).resolve()
for path in (out, source):
    if any('tcc_reference' in p.lower() for p in path.parts):
        parser.error('forbidden reference path')
historical = ('fss_campaign_', 'refine_n16_32', 'fss_core_therm_n16_32',
              'fss_phase_a_g1.15', 'fss_phase_a2_g1.15', 'cpp_cpu', 'so5_sphere_qmc')
if any(any(tag in part.lower() for tag in historical) for part in out.parts):
    parser.error('historical campaign output is forbidden')
if out == source or out in source.parents or source in out.parents:
    parser.error('input report and output must be disjoint')
if not source.is_file():
    parser.error('upload --step1-report before planning or submission')
evidence = json.loads(source.read_text(encoding='utf-8'))
if evidence.get('ed_used') is not False or not isinstance(evidence.get('local_sensitivities', {}).get('results'), list):
    parser.error('Step 1 report must be blind and contain local_sensitivities.results')
if evidence.get('gate', {}).get('checks', {}).get('input_identity_and_completeness') is not True:
    parser.error('Step 1 input identity/completeness must have passed')

required = ('cluster/run_cpp_fss_step2_controls.py', 'cluster/analyze_fss_step2_controls.py',
            'cluster/run_cpp_high_rank_spectrum.py', 'cluster/run_cpp_fss_phase_a.py',
            'cluster/fss_step1_windows.py', 'cluster/analyze_fss_phase_a.py',
            'cluster/analyze_fss_phase_a2.py', 'cluster/fss_g_cal_analysis.py',
            'so5_sphere_qmc/parallel.py')
hashes = {}
for relative in required:
    paths = [wd/relative for wd in (v4, v3)]
    if any(not p.is_file() for p in paths):
        parser.error('missing Python file in v4/v3: '+relative)
    pair = [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
    if pair[0] != pair[1]:
        parser.error('v4/v3 Python mismatch: '+relative+'; upload the same reviewed Python file to both')
    hashes[relative] = pair[0]
native = {}
for arch, wd in (('v4', v4), ('v3', v3)):
    lib = wd/'cpp_cpu/libdqcp_cpu.so'
    if not lib.is_file():
        parser.error('missing frozen native library: '+str(lib))
    native[arch] = dict(path=str(lib), sha256=hashlib.sha256(lib.read_bytes()).hexdigest())

out.mkdir(parents=True, exist_ok=True)
lock = out/'.step2_submission.lock'
try:
    fd = os.open(str(lock),os.O_CREAT | os.O_EXCL | os.O_WRONLY)
except FileExistsError:
    parser.error('campaign submission lock exists; inspect its owner before retrying')
with os.fdopen(fd,'w',encoding='utf-8') as stream:
    json.dump(dict(pid=os.getpid(),dry_run=dry,started=datetime.datetime.now().astimezone().isoformat()),stream)
def release_lock():
    try:
        lock.unlink()
    except FileNotFoundError:
        pass
atexit.register(release_lock)
receipt_path = out/'submission_receipt.json'
if receipt_path.exists():
    previous = json.loads(receipt_path.read_text(encoding='utf-8'))
    if previous.get('dry_run') is not True:
        parser.error('existing non-dry-run receipt: refusing duplicate campaign submission')
(out/'logs').mkdir(exist_ok=True)

def atomic(path, value):
    temp = path.with_name(path.name+'.tmp')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    temp.replace(path)

plan_cmd = [python, str(v4/'cluster/run_cpp_fss_step2_controls.py'), '--write-plan', str(out/'step2_plan.json')]
if args.smoke_only:
    plan_cmd.append('--smoke-only')
subprocess.run(plan_cmd, check=True, cwd=str(v4))
plan = json.loads((out/'step2_plan.json').read_text(encoding='utf-8'))
tasks = plan['tasks']
if len(tasks) != (4 if args.smoke_only else 16):
    parser.error('unexpected fixed matrix size')
if not args.smoke_only:
    have = {(r.get('n'), r.get('target_g'), r.get('observable'))
            for r in evidence['local_sensitivities']['results']}
    need = {(s['cfg']['n'], s['cfg']['g'], key) for s in tasks
            for key in ('R_perp','R_tilde','Binder','lambda_pi2')}
    if not need.issubset(have):
        parser.error('Step 1 report is missing planned sensitivity rows; no jobs submitted')

def estimated_minutes(spec):
    c = spec['cfg']
    # Supplied timing reference; no measured speed claim on other processors.
    size_factor = 1. if c['n'] == 32 else 1./2.75
    return (115.*(c['warmup']+c['sweeps'])/4200.*c['slices']/340.
            *size_factor*256./c['workers'])

tasks.sort(key=lambda s: (-estimated_minutes(s), s['task_id']))
pools = {}
for arch, count, n in (('epyc9755', 5, 32), ('xeon84xx', 3, 24), ('epyc7j13', 3, 24)):
    chosen = [s for s in tasks if (s['cfg']['n'] == n and
        (('epyc9755' in s['constraint']) if arch == 'epyc9755' else
         ('xeon' in s['constraint']) if arch == 'xeon84xx' else s['arch'] == 'v3'))]
    loads = [0.]*count
    for spec in chosen:
        loads[loads.index(min(loads))] += estimated_minutes(spec)
    pools[arch] = dict(slots=count, nominal_slot_minutes=loads, nominal_makespan_minutes=max(loads),
                      warning='Linear sweep/slice/core scaling only; per-core speed, tuning, g, queueing and I/O are unmeasured.')

receipt = dict(schema=1, campaign='fss_step2_controls_20261207', dry_run=dry,
    created_at=datetime.datetime.now().astimezone().isoformat(), workdir_v4=str(v4), workdir_v3=str(v3),
    out_dir=str(out), step1_report=dict(path=str(source),sha256=hashlib.sha256(source.read_bytes()).hexdigest()),
    python_files_sha256=hashes, frozen_native=native, task_count=len(tasks), jobs=[],
    analysis_job=None, scheduling_estimate=pools, status='submitting', submission_errors=[])
commands = ['#!/usr/bin/env bash', 'set -euo pipefail', '# DRY_RUN='+str(int(dry))]

def save():
    atomic(receipt_path, receipt)
    path = out/'submission_commands.sh'
    temporary = path.with_name(path.name+'.tmp')
    temporary.write_text('\n'.join(commands)+'\n',encoding='utf-8')
    temporary.replace(path)

def wrapped(wd, argv, metadata):
    q = shlex.quote
    return ('set -eu\ncd '+q(str(wd))+'\n'
        'export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg\n'
        'export PYTHONDONTWRITEBYTECODE=1\n'
        'export LD_LIBRARY_PATH='+q(str(wd/'cpp_cpu/runtime_libs')+':'+str(wd/'cpp_cpu'))+':"${LD_LIBRARY_PATH:-}"\n'
        'if [ -n "${SLURM_JOB_ID:-}" ]; then printf "%s job=%s node=%s\\n" '
        +q(metadata)+' "${SLURM_JOB_ID}" "$(hostname)" >&2; fi\n'
        'exec '+shlex.join(argv))

def submit(command, dry_id):
    commands.append(shlex.join(command))
    save()  # attempted commands survive a scheduler failure
    if dry:
        return dry_id
    answer = subprocess.run(command,check=True,text=True,stdout=subprocess.PIPE).stdout.strip()
    jid = answer.split(';',1)[0]
    if not jid.isdigit():
        raise RuntimeError('invalid sbatch --parsable response: '+repr(answer))
    return jid

save()
try:
    for spec in tasks:
        wd = v3 if spec['arch'] == 'v3' else v4
        argv = [python,'-u','cluster/run_cpp_fss_step2_controls.py','--out-dir',str(out),'--task-id',spec['task_id']]
        if args.smoke_only:
            argv.append('--smoke-only')
        command = ['sbatch','--parsable','--partition=normal','--nodes=1','--ntasks=1',
            '--constraint='+spec['constraint'],'--cpus-per-task='+str(spec['slurm_cpus']),
            '--threads-per-core=1','--hint=nomultithread','--mem='+spec['slurm_mem'],
            '--time='+spec['slurm_time'],'--job-name='+spec['task_id'],
            '--output='+str(out/'logs/%j_%x.out'),'--error='+str(out/'logs/%j_%x.err'),
            '--wrap='+wrapped(wd,argv,'step2 '+spec['task_id']+' arch='+spec['arch'])]
        jid = submit(command,'DRY_%03d' % (len(receipt['jobs'])+1))
        receipt['jobs'].append(dict(job_id=jid,task_id=spec['task_id'],arch=spec['arch'],
            cfg=spec['cfg'],constraint=spec['constraint'],nominal_minutes=estimated_minutes(spec),command=command))
        save()
        print(jid+';'+spec['task_id']+';'+spec['arch'],flush=True)
except Exception as exc:
    receipt['submission_errors'].append(dict(error=str(exc),type=type(exc).__name__,
        attempted_task=spec['task_id'],scheduler_acceptance='unconfirmed; inspect Slurm before any retry'))
finally:
    # afterany is deliberate: failed/missing controls must still be reported.
    ids = [row['job_id'] for row in receipt['jobs']]
    if ids:
        dependency = 'afterany:'+':'.join(ids)  # Slurm syntax, not a field delimiter.
        argv = [python,'-u','cluster/analyze_fss_step2_controls.py','--raw-dir',str(out),
                '--step1-report',str(source),'--out-dir',str(out/'reports'),'--bootstrap','400','--seed','20261207']
        if args.smoke_only:
            argv.append('--smoke-only')
        command = ['sbatch','--parsable','--partition=normal','--nodes=1','--ntasks=1',
            '--cpus-per-task=4','--mem=32G','--time=02:00:00','--dependency='+dependency,
            '--job-name=fss_step2_analysis','--output='+str(out/'logs/%j_analysis.out'),
            '--error='+str(out/'logs/%j_analysis.err'),'--wrap='+wrapped(v4,argv,'step2 analysis')]
        try:
            jid = submit(command,'DRY_ANALYSIS')
            receipt['analysis_job'] = dict(job_id=jid,dependency=dependency,command=command)
        except Exception as exc:
            receipt['submission_errors'].append(dict(stage='analysis_submission',error=str(exc),type=type(exc).__name__))
    receipt['status'] = 'submission_failed' if receipt['submission_errors'] else 'dry_run' if dry else 'submitted'
    save()
if receipt['submission_errors']:
    print(json.dumps(receipt['submission_errors']),file=sys.stderr)
    raise SystemExit(1)
print('receipt='+str(receipt_path),file=sys.stderr)
PY
