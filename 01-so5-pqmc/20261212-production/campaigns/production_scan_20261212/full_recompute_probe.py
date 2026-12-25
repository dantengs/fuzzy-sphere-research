"""Recompute one archived N8 pilot chain from its original input.

Run as an isolated compute-node Slurm task. Input and restored runtime are
read-only. Outputs are exclusively created below a fresh scratch directory.
The result compares each logical array with the externally pinned original
array inventory; it is a reproducibility test, not a new independent chain.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import uuid

ROOT = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_staging')
RESTORE = ROOT/'runtime_restore_probe_70335e71d4a3'
STAGE_PIN = '197dbb1a2fa455ce31ce4fbf3936d197c0133fbb70e8880e2e28c2a4cc3aa1ee'
REPLAY_PIN = 'cb2d162340182eb5c2c803e03127c907bb3ab0129c934e918f7d116bdbdde766'
SOLVER_PIN = 'bfc7c5f49397f8648b236089e660215ed09b44b549770131984440f8dbd330ec'
BLAS_PIN = '06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b'


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(4*1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save(path, data):
    with Path(path).open('x', encoding='utf-8') as f:
        json.dump(data, f, sort_keys=True, indent=2, allow_nan=False)
        f.write('\n'); f.flush(); os.fsync(f.fileno())


def solver_call(solver, inp, out, blas, attempt, inp_sha, *, stop=None):
    out.mkdir(mode=0o700, exist_ok=False)
    cmd = [str(solver), str(inp), str(out), str(blas), attempt, inp_sha]
    if stop is not None: cmd += ['--stop-after', str(stop)]
    started = datetime.now(timezone.utc).isoformat()
    # Match the frozen launcher: no inherited LD_LIBRARY_PATH or callbacks.
    env = dict(LC_ALL='C', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    try:
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=1650)
    except subprocess.TimeoutExpired as exc:
        def text_or_none(value):
            return value.decode('utf-8', 'replace') if isinstance(value, bytes) else value
        save(out.parent/(out.name+'-attempt.json'), dict(command=cmd, start_utc=started,
             status='TIMEOUT', timeout_seconds=1650, stdout=text_or_none(exc.stdout),
             stderr=text_or_none(exc.stderr)))
        raise
    save(out.parent/(out.name+'-attempt.json'), dict(command=cmd, start_utc=started,
        end_utc=datetime.now(timezone.utc).isoformat(), returncode=proc.returncode,
        stdout=proc.stdout, stderr=proc.stderr))
    if proc.returncode != 0:
        raise RuntimeError('restored solver failed: '+str(proc.returncode))
    summary = json.loads(proc.stdout)
    if summary['resumed'] != 0:
        raise ValueError('test unexpectedly resumed a prior chain')
    return summary


def main(out, script_sha256):
    if not re.fullmatch(r'[0-9a-f]{64}', script_sha256) or digest(__file__) != script_sha256:
        raise ValueError('probe script does not match external SHA256')
    out = Path(out)
    if out.resolve(strict=True) != out or out.parent != ROOT or not out.name.startswith('full_recompute_probe_'):
        raise ValueError('use a fresh dedicated probe directory')
    data = out/'data'
    data.mkdir(mode=0o700, exist_ok=False)
    if digest(RESTORE/'stage.json') != STAGE_PIN or digest(RESTORE/'result.json') != REPLAY_PIN:
        raise ValueError('restored runtime has no pinned successful stage and field replay')
    stage = json.loads((RESTORE/'stage.json').read_text(encoding='utf-8'))
    if digest(RESTORE/'probe.py') != stage['probe_sha256']:
        raise ValueError('restore checker changed')
    spec = importlib.util.spec_from_file_location('restore_checker', RESTORE/'probe.py')
    check = importlib.util.module_from_spec(spec); spec.loader.exec_module(check)
    manifest = json.loads((RESTORE/'backup-manifest.json').read_text(encoding='utf-8'))
    if digest(RESTORE/'backup-manifest.json') != check.BACKUP_PIN:
        raise ValueError('NAS manifest changed')
    check.verify_copy(RESTORE, manifest); check.verify_mapped_freeze(RESTORE)
    source_record = check.verify_archive()
    source = check.CHAIN
    node = os.uname().nodename
    expected_node = 'epyc7j13-256-1'
    if node.split('.')[0] != expected_node:
        raise ValueError('must run on original verified CPU node')
    dependencies = {}
    for line in manifest['compute_nodes'][expected_node]['dependency_sha256'].splitlines():
        wanted, original_path = line.split('  ', 1)
        if original_path.startswith('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/'):
            mapped = RESTORE/'runtime'/Path(original_path).name
        elif original_path.startswith('/lib64/'):
            mapped = Path(original_path)
        else:
            raise ValueError('unexpected recorded dependency: '+original_path)
        if digest(mapped) != wanted:
            raise ValueError('runtime dependency differs: '+original_path)
        dependencies[original_path] = dict(checked_path=str(mapped), sha256=wanted)
    if digest(sys.executable) != manifest['python_executable_sha256']:
        raise ValueError('Python interpreter differs from recorded environment')
    original = json.loads((source/'summary.json').read_text(encoding='utf-8'))['original']
    inp = data/'input.bin'
    with (source/'input.bin').open('rb') as src, inp.open('xb') as dst:
        while True:
            block = src.read(4*1024*1024)
            if not block: break
            dst.write(block)
        dst.flush(); os.fsync(dst.fileno())
    inp_sha = digest(inp)
    if inp_sha != source_record['chain_identity']['input_sha256']:
        raise ValueError('copied input differs from externally pinned original')
    solver = RESTORE/'release'/'build'/'dqcp_cpu'
    blas = RESTORE/'runtime'/Path(check.BLAS_ORIGINAL).name
    if digest(solver) != SOLVER_PIN or digest(blas) != BLAS_PIN:
        raise ValueError('wrong restored solver or BLAS')
    sys.path.insert(0, str(RESTORE/'release'/'src'))
    from frontend import archive
    import numpy as np
    if RESTORE/'release'/'src' not in Path(archive.__file__).resolve().parents:
        raise ValueError('did not import restored analysis code')
    archived_receipt, archived = archive.generation(source)
    smoke = solver_call(solver, inp, data/'smoke', blas, uuid.uuid4().hex, inp_sha, stop=4)
    smoke_receipt, smoke_data = archive.generation(data/'smoke')
    if smoke['sweeps'] != 4 or smoke['measurements'] != 0:
        raise ValueError('invalid four-sweep smoke')
    expected_accept = np.unpackbits(archived['accepted_bits'], axis=-1,
                                    count=smoke_data['accepted'].shape[1])[:4]
    if not np.array_equal(smoke_data['accepted'], expected_accept):
        raise ValueError('four-sweep acceptance differs')
    for name in ('rng_words', 'target', 'reweight', 'slice_steps', 'collective_step', 'collective_accept'):
        if name not in smoke_data or not np.array_equal(smoke_data[name], archived[name][:4]):
            raise ValueError('four-sweep trajectory differs: '+name)
    write_new = data/'smoke-verified.json'
    save(write_new, dict(status='PASS', sweeps=4, source_input_sha256=inp_sha,
                         checked=['accepted','rng_words','target','reweight','slice_steps',
                                  'collective_step','collective_accept']))
    full = solver_call(solver, inp, data/'full', blas, uuid.uuid4().hex, inp_sha)
    if full['sweeps'] != 2320 or full['measurements'] != 360:
        raise ValueError('full run is incomplete')
    receipt, arrays = archive.generation(data/'full')
    if (receipt['binary_sha256'] != SOLVER_PIN or receipt['blas_sha256'] != BLAS_PIN or
            receipt['input_sha256'] != inp_sha or receipt['run_id'] != archived_receipt['run_id']):
        raise ValueError('full run identity mismatch')
    differences = {}
    for name in sorted(set(original) | set(arrays)):
        want = original.get(name)
        if name not in arrays:
            differences[name] = dict(reason='MISSING_RECOMPUTED', expected=want)
            continue
        arr = arrays[name]
        got = dict(dtype=arr.dtype.str, shape=list(arr.shape), sha256=hashlib.sha256(arr.tobytes()).hexdigest())
        if want != got:
            differences[name] = dict(reason='ARRAY_NOT_BITWISE_IDENTICAL', expected=want, actual=got)
    # Ensure that neither original archive nor restored runtime changed during the run.
    check.verify_archive(); check.verify_copy(RESTORE, manifest); check.verify_mapped_freeze(RESTORE)
    env = {'LC_ALL':'C', 'PATH':'/usr/bin:/bin'}
    solver_ldd = subprocess.run(['ldd', str(solver)], env=env, check=True, text=True, capture_output=True).stdout
    blas_ldd = subprocess.run(['ldd', str(blas)], env=env, check=True, text=True, capture_output=True).stdout
    if 'not found' in solver_ldd or 'not found' in blas_ldd or str(RESTORE/'runtime') not in blas_ldd:
        raise ValueError('runtime dependency mapping failed')
    result = dict(schema='restored-runtime-full-recompute/1', status='PASS_BITWISE' if not differences else 'DIFFERENT',
        node=node, job=os.getenv('SLURM_JOB_ID'), original_archive=str(source),
        original_archive_verification_sha256=check.CHAIN_PIN, original_input_sha256=inp_sha,
        run_id=receipt['run_id'], solver=str(solver), solver_sha256=SOLVER_PIN,
        blas=str(blas), blas_sha256=BLAS_PIN, restored_freeze_sha256=check.FREEZE_PIN,
        backup_manifest_sha256=check.BACKUP_PIN, restored_stage_sha256=STAGE_PIN,
        restored_field_replay_sha256=REPLAY_PIN, probe_script_sha256=script_sha256,
        original_arrays=len(original),
        recomputed_arrays=len(arrays), differences=differences, smoke=smoke, full=full,
        solver_ldd=solver_ldd, blas_ldd=blas_ldd, verified_original_dependencies=dependencies,
        python=sys.version, python_executable_sha256=digest(sys.executable),
        source='Rerun from original input and PCG64; the saved acceptance decisions were not fed to the solver.',
        limitations=['Reuses current node system libraries and existing Python environment.',
                     'Only one N8 chain on this CPU and numerical environment.',
                     'A matching trajectory does not establish thermalization or physical convergence.',
                     'This rerun duplicates a historical RNG stream and is not an independent sample.'])
    save(out/'result.json', result)
    print(json.dumps(dict(result=str(out/'result.json'), sha256=digest(out/'result.json'),
                          status=result['status'], mismatches=len(differences))))
    if differences:
        raise SystemExit(1)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--script-sha256', required=True)
    args = p.parse_args()
    main(args.output, args.script_sha256)
