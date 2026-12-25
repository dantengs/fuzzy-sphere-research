#!/usr/bin/env python3
"""Submit only the raw basis/sector/transition DAG; Python >=3.9, standard library."""
import argparse
from contextlib import contextmanager
import os
import datetime as dt
import getpass
import hashlib
import json
import math
from pathlib import Path
import re
import shlex
import subprocess
import sys
import uuid

NODES = [
    ('basis', 'basis', '', ()),
    ('sector_scalar', 'sector', 'scalar', ('basis',)),
    ('sector_descendant', 'sector', 'descendant', ('basis',)),
    ('sector_stress', 'sector', 'stress', ('basis',)),
    ('sector_vector', 'sector', 'vector', ('basis',)),
    ('transition_generator', 'transition', 'generator', ('sector_scalar', 'sector_descendant')),
    ('transition_vector_insertion', 'transition', 'vector_insertion', ('sector_scalar', 'sector_vector')),
    ('collect', 'collect', '', ('sector_scalar', 'sector_descendant', 'sector_stress',
                              'sector_vector', 'transition_generator', 'transition_vector_insertion')),
]
ACTIVE = {'PENDING', 'RUNNING', 'CONFIGURING', 'COMPLETING', 'SUSPENDED', 'RESIZING', 'STAGE_OUT'}
RAW_STAGE_WORKER_BUDGET = 1
RAW_STAGE_PREFETCH_ENABLED = False

def command(argv):
    return subprocess.run(argv, check=True, text=True, capture_output=True).stdout

def timestamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def atomic_json(path, data):
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
    tmp.replace(path)

def duration(value):
    if value.upper() in ('UNLIMITED', 'INFINITE'):
        return math.inf
    if not re.fullmatch(r'\d+(?:-\d+)?(?::\d+){0,2}', value):
        raise ValueError('invalid Slurm time: ' + value)
    days, body = value.split('-', 1) if '-' in value else ('0', value)
    fields = [int(v) for v in body.split(':')]
    if '-' in value:
        h, m, s = (fields + [0, 0])[:3]
    elif len(fields) == 1:
        h, m, s = 0, fields[0], 0
    elif len(fields) == 2:
        h, m, s = 0, fields[0], fields[1]
    else:
        h, m, s = fields
    return int(days) * 86400 + h * 3600 + m * 60 + s

def discover_partitions(run):
    partitions = {}
    for line in run(['sinfo', '--noheader', '--format=%P|%a|%l']).splitlines():
        fields = line.strip().split('|')
        if len(fields) != 3:
            raise ValueError('unexpected sinfo row: ' + line)
        name, state, limit = [v.strip() for v in fields]
        if state.lower() == 'up':
            partitions[name.rstrip('*')] = duration(limit)
    if not partitions:
        raise ValueError('sinfo reports no UP partitions')
    return partitions

def partitions_for(available, explicit, requested_time):
    needed = duration(requested_time)
    if needed <= 0:
        raise ValueError('job time must be positive')
    if explicit:
        names = list(dict.fromkeys(explicit.split(',')))
        if any(not n or n not in available for n in names):
            raise ValueError('explicit partitions must all be UP: ' + explicit)
        bad = [n for n in names if available[n] < needed]
        if bad:
            raise ValueError('requested time exceeds explicit partition limit: ' + ','.join(bad))
    else:
        names = sorted(n for n, limit in available.items() if limit >= needed)
    if not names:
        raise ValueError('no UP partition accepts requested time ' + requested_time)
    return ','.join(names)

def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--model', choices=('o5', 'dqcp'), required=True)
    p.add_argument('--N', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--deploy', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--V0', type=float)
    p.add_argument('--U1', type=float)
    p.add_argument('--h1', type=float)
    for key, default in [('initial-nev', 24), ('min-states', 24), ('guard', 2), ('max-states', 512)]:
        p.add_argument('--' + key, type=int, default=default)
    p.add_argument('--tol', type=float, default=1e-8)
    p.add_argument('--atol', type=float, default=1e-7)
    p.add_argument('--energy-gap', type=float)
    p.add_argument('--partition', help='comma-separated UP partitions; default discovers ALL eligible UP partitions')
    p.add_argument('--nodelist')
    p.add_argument('--cpus', type=int, default=8)
    p.add_argument('--mem', default='16G')
    p.add_argument('--time', default='1-00:00:00')
    for stage in ('basis', 'sector', 'transition'):
        p.add_argument('--' + stage + '-cpus', type=int)
        p.add_argument('--' + stage + '-mem')
        p.add_argument('--' + stage + '-time')
    p.add_argument('--julia', default='/cluster/releases/current/software/julia/1.11.7/bin/julia')
    p.add_argument('--depot', help='literal JULIA_DEPOT_PATH; default DEPLOY/depot')
    p.add_argument('--julia-threads', type=int, help='default: each job CPU allocation')
    p.add_argument('--blas-threads', type=int, default=1)
    p.add_argument('--plan', action='store_true', help='print config, DAG and commands; never submit or write output')
    p.add_argument('--resume', action='store_true', help='reuse complete manifests and tracked active jobs; one attempt per missing stage')
    return p

def configuration(a):
    if min(a.cpus, a.blas_threads) < 1 or (a.julia_threads is not None and a.julia_threads < 1):
        raise ValueError('CPU and thread counts must be positive')
    if a.N < 2 or min(a.initial_nev, a.min_states, a.max_states) < 1 or a.guard < 1:
        raise ValueError('invalid N or state counts')
    if a.initial_nev > a.max_states or a.min_states + a.guard > a.max_states:
        raise ValueError('max-states must cover initial-nev and min-states + guard')
    if any(not math.isfinite(x) or x <= 0 for x in (a.tol, a.atol)):
        raise ValueError('tol and atol must be positive finite numbers')
    if a.energy_gap is not None and (not math.isfinite(a.energy_gap) or a.energy_gap < 0):
        raise ValueError('energy-gap must be finite and nonnegative')
    cfg = dict(model=a.model, N=a.N, initial_nev=a.initial_nev, min_states=a.min_states,
               guard=a.guard, max_states=a.max_states, tol=a.tol, atol=a.atol)
    required = ('V0',) if a.model == 'dqcp' else ('U1', 'h1')
    irrelevant = ('U1', 'h1') if a.model == 'dqcp' else ('V0',)
    if any(getattr(a, k) is not None for k in irrelevant):
        raise ValueError('couplings for the other model are not accepted')
    for key in required:
        value = getattr(a, key)
        if value is None or not math.isfinite(value):
            raise ValueError('--' + key + ' must be explicitly supplied and finite')
        cfg[key] = value
    if a.energy_gap is not None:
        cfg['energy_gap'] = a.energy_gap
    scientific = {k: v for k, v in cfg.items() if k not in ('initial_nev', 'max_states')}
    fingerprint = hashlib.sha256(json.dumps(scientific, sort_keys=True, separators=(',', ':'),
                                           allow_nan=False).encode('utf-8')).hexdigest()
    cfg.update(output=str(a.output.resolve()), scientific_config_sha256=fingerprint,
               julia_threads=a.julia_threads or a.cpus, blas_threads=a.blas_threads,
               stage_workers=RAW_STAGE_WORKER_BUDGET,
               prefetch_enabled=RAW_STAGE_PREFETCH_ENABLED)
    return cfg

def toml_text(cfg):
    return ''.join(k + ' = ' + json.dumps(v, ensure_ascii=False, allow_nan=False) + '\n'
                   for k, v in cfg.items())

def resources(a, stage, available):
    override = getattr(a, stage + '_cpus', None)
    cpus = a.cpus if override is None else override
    mem = getattr(a, stage + '_mem', None) or a.mem
    wall = getattr(a, stage + '_time', None) or a.time
    threads = a.julia_threads or cpus
    if min(cpus, threads, a.blas_threads) < 1 or threads > cpus:
        raise ValueError('CPU/thread counts must be positive; Julia threads must fit each job')
    if threads * a.blas_threads > cpus:
        raise ValueError('Julia-thread x BLAS-thread budget must fit each job CPU allocation')
    if mem != '0' and not re.fullmatch(r'[1-9]\d*(?:[KMGTP](?:B)?)?', mem, re.IGNORECASE):
        raise ValueError('memory must be 0 (all node memory) or a positive Slurm size, e.g. 16G')
    return dict(cpus=cpus, mem=mem, time=wall, threads=threads,
                partition=partitions_for(available, a.partition, wall))

def completed(output, key, fingerprint):
    path = output / 'manifests' / (key + '.toml')
    if not path.exists():
        return False
    # Parse only the two scalar completion-contract keys, no optional TOML package.
    text = path.read_text(encoding='utf-8-sig')
    done = re.findall(r'^\s*complete\s*=\s*(true|false)\s*(?:#.*)?$', text, re.MULTILINE)
    hashes = re.findall(r'^\s*scientific_config_sha256\s*=\s*"([a-fA-F0-9]{64})"\s*(?:#.*)?$', text, re.MULTILINE)
    if len(done) != 1 or len(hashes) != 1:
        raise ValueError('invalid completion manifest: ' + str(path))
    if hashes[0].lower() != fingerprint:
        raise ValueError('scientific configuration differs from manifest: ' + str(path))
    return done[0] == 'true'

def queue_snapshot(run, tracked_names):
    by_name = {}
    for line in run(['squeue', '--noheader', '--user=' + getpass.getuser(), '--format=%i|%T|%j']).splitlines():
        fields = line.strip().split('|', 2)
        if len(fields) != 3:
            raise ValueError('unexpected squeue row: ' + line)
        jid, state, name = fields
        if name in tracked_names and state in ACTIVE:
            if name in by_name:
                raise ValueError('multiple active jobs share tracked name: ' + name)
            by_name[name] = (jid, state)
    return by_name

def sbatch_command(a, cfg_path, key, stage, item, job_name, dependencies, r):
    cmd = ['sbatch', '--parsable', '--nodes=1', '--ntasks=1', '--kill-on-invalid-dep=yes',
           '--job-name=' + job_name, '--partition=' + r['partition'],
           '--cpus-per-task=' + str(r['cpus']), '--mem=' + r['mem'], '--time=' + r['time'],
           '--output=' + str(a.output / 'scheduler' / (key + '-%j.out'))]
    if a.nodelist:
        cmd.append('--nodelist=' + a.nodelist)
    if dependencies:
        cmd.append('--dependency=afterok:' + ':'.join(dependencies))
    cmd += [str(a.deploy / 'cluster' / 'raw_stage.sbatch'), str(a.deploy), str(cfg_path),
            stage, item, str(a.output), str(r['cpus']), str(r['threads']), str(a.blas_threads),
            a.julia, a.depot or str(a.deploy / 'depot')]
    return cmd

def _main(a, run):
    a.output = a.output.resolve(); a.deploy = a.deploy.resolve()
    cfg = configuration(a); fingerprint = cfg['scientific_config_sha256']
    available = discover_partitions(run)
    allocation = {stage: resources(a, stage, available) for stage in ('basis', 'sector', 'transition', 'collect')}
    for stage, budget in allocation.items():
        cfg[stage + '_cpu_budget'] = budget['cpus']
        cfg[stage + '_julia_threads'] = budget['threads']
        cfg[stage + '_blas_threads'] = a.blas_threads
        cfg[stage + '_memory_request'] = budget['mem']
    receipt_path = a.output / 'scheduler_jobs.json'
    cfg_path = a.output / 'raw_config.toml'
    if receipt_path.exists():
        if not a.resume:
            raise ValueError('output has a receipt; use --resume to avoid duplicate jobs')
        receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
        if receipt['scientific_config_sha256'] != fingerprint:
            raise ValueError('scientific configuration differs from existing receipt')
    else:
        receipt = dict(schema=1, campaign_id=uuid.uuid4().hex[:10], scientific_config_sha256=fingerprint,
                       created=timestamp(), jobs={})
    tracked_names = {record['job_name'] for record in receipt['jobs'].values() if 'job_name' in record}
    queue = queue_snapshot(run, tracked_names) if a.resume and receipt['jobs'] else {}
    planned = []; resolved = {}
    for key, stage, item, parents in NODES:
        if completed(a.output, key, fingerprint):
            if not a.resume:
                raise ValueError('completed results exist; use --resume')
            resolved[key] = None
            planned.append(dict(key=key, stage=stage, item=item, parents=list(parents), action='complete'))
            continue
        record = receipt['jobs'].get(key, {})
        name = record.get('job_name', 'raw_' + a.model + '_N' + str(a.N) + '_' + key + '_' + receipt['campaign_id'])
        deps = [resolved[p] for p in parents if resolved[p] is not None]
        active = queue.get(name)
        if active:
            original = record.get('dependency_job_ids', [])
            if any(j not in original for j in deps):
                raise ValueError('active job has obsolete dependencies: ' + active[0] + '; wait for Slurm cancellation before resuming')
            resolved[key] = active[0]
            planned.append(dict(key=key, stage=stage, item=item, parents=list(parents),
                                action='active', job_id=active[0], job_name=name))
        else:
            placeholder = '<' + key + '>'
            cmd = sbatch_command(a, cfg_path, key, stage, item, name, deps, allocation[stage])
            planned.append(dict(key=key, stage=stage, item=item, parents=list(parents),
                                action='submit', job_name=name, command=cmd))
            resolved[key] = placeholder
    if a.plan:
        print(json.dumps(dict(config=cfg, config_toml=toml_text(cfg), partitions={k: ("UNLIMITED" if math.isinf(v) else v) for k,v in available.items()},
                              dag=planned, commands=[shlex.join(n['command']) for n in planned if n['action']=='submit']),
                         indent=2, ensure_ascii=False))
        return dict(config=cfg, dag=planned)
    a.output.mkdir(parents=True, exist_ok=True)
    (a.output / 'scheduler').mkdir(exist_ok=True)
    if not receipt_path.exists():
        # Exclusive creation prevents two fresh invocations owning the same output.
        with receipt_path.open('x', encoding='utf-8') as stream:
            json.dump(receipt, stream, indent=2)
    cfg_path.write_text(toml_text(cfg), encoding='utf-8')
    resolved = {}
    for node in planned:
        key = node['key']
        if node['action'] == 'complete':
            resolved[key] = None
            continue
        if node['action'] == 'active':
            resolved[key] = node['job_id']
            receipt['jobs'].setdefault(key, {}).update(job_id=node['job_id'], job_name=node['job_name'], state='active')
            atomic_json(receipt_path, receipt)
            continue
        deps = [resolved[p] for p in node['parents'] if resolved[p] is not None]
        cmd = sbatch_command(a, cfg_path, key, node['stage'], node['item'], node['job_name'], deps,
                             allocation[node['stage']])
        prior = receipt['jobs'].get(key, {})
        history = prior.get('previous_job_ids', []) + ([prior['job_id']] if prior.get('job_id') else [])
        receipt['jobs'][key] = dict(job_name=node['job_name'], dependency_job_ids=deps, command=cmd,
                                   previous_job_ids=history, state='submitting', updated=timestamp())
        atomic_json(receipt_path, receipt)
        try:
            answer = run(cmd).strip().split(';', 1)[0]
            if not re.fullmatch(r'\d+', answer):
                raise RuntimeError('sbatch returned no unambiguous job ID: ' + answer)
        except Exception as err:
            receipt['jobs'][key].update(state='submission_failed', error=str(err), updated=timestamp())
            atomic_json(receipt_path, receipt)
            raise
        receipt['jobs'][key].update(job_id=answer, state='submitted', updated=timestamp())
        atomic_json(receipt_path, receipt)
        resolved[key] = answer
        print(key + ' ' + answer, flush=True)
    return receipt

@contextmanager
def submission_lock(path):
    # Advisory lock releases on process exit, including interrupted submissions.
    with path.open('a+b') as stream:
        if stream.tell() == 0:
            stream.write(b'0'); stream.flush()
        stream.seek(0)
        try:
            if os.name == 'nt':
                import msvcrt
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as err:
            raise RuntimeError('another submission process owns this output directory') from err
        try:
            yield
        finally:
            stream.seek(0)
            if os.name == 'nt':
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)

def main(argv=None, run=command):
    a = parser().parse_args(argv)
    configuration(a)
    if a.plan:
        return _main(a, run)
    a.output = a.output.resolve()
    a.output.mkdir(parents=True, exist_ok=True)
    with submission_lock(a.output / '.scheduler-submit.lock'):
        return _main(a, run)
if __name__ == '__main__':
    try:
        main()
    except (ValueError, RuntimeError, OSError, subprocess.CalledProcessError) as err:
        print('raw submission stopped: ' + str(err), file=sys.stderr)
        sys.exit(1)
