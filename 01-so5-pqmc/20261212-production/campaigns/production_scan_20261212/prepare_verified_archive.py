"""Create and verify one full-observation pilot archive; never delete or move sources.

Run with the frozen pilot release on PYTHONPATH. The immutable campaign and
release manifest SHA256s must be supplied from independently retained records.
This is a staging operation, not permission to discard checkpoints.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from datetime import datetime, timezone

import numpy as np
from frontend import analysis, archive, compact
from validation.replay import replay

PILOT_ROOT = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')
RELEASE = PILOT_ROOT/'release'
STAGING = PILOT_ROOT/'archive_staging'
MEASUREMENT_ARRAYS = ('singlet_one', 'singlet_two', 'components', 'spin', 'spin_one', 'structure')
OMITTED = {'fields', '_params', '_rng'}


def checked_file_tree(root):
    result = {}
    for p in sorted(root.rglob('*')):
        if p.is_symlink():
            raise ValueError('symlink in tree: '+str(p))
        if p.is_file():
            result[str(p.relative_to(root))] = dict(sha256=archive.digest(p), bytes=p.stat().st_size)
        elif not p.is_dir():
            raise ValueError('non-regular tree entry: '+str(p))
    return result


def same(a, b):
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def digest_array(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def verify_submission_identity(audit_text, job, cid, submissions, release_pin, config_sha256):
    """Bind the actual Slurm task to the successful submission of its array."""
    rows = re.findall(r'(?m)^JobId=([0-9]+)\s+ArrayJobId=([0-9]+)\s+'
                      r'ArrayTaskId=([0-9]+)(?:\s|$)', audit_text)
    if len(rows) != 1:
        raise ValueError('missing or ambiguous Slurm task identity')
    actual_job, array_job, array_task = rows[0]
    if actual_job != job or int(array_task) != cid:
        raise ValueError('worker job or array task identity mismatch')
    matched = []
    for path, candidate in submissions:
        if (candidate.get('job') == array_job and candidate.get('exit_code') == 0 and
            candidate.get('release_sha256') == release_pin and
            candidate.get('config_sha256') == config_sha256 and
            cid in candidate.get('chain_ids', [])):
            matched.append(path)
    if len(matched) != 1:
        raise ValueError('ambiguous or missing array-bound submission receipt')
    return matched[0], dict(job_id=actual_job, array_job_id=array_job, array_task_id=int(array_task))


def check_registration(chain, campaign_pin, release_pin):
    point, campaign_dir = chain.parent, chain.parent.parent
    campaign_path = campaign_dir/'campaign.json'
    if archive.digest(campaign_path) != campaign_pin:
        raise ValueError('campaign pin mismatch')
    camp = json.loads(campaign_path.read_text())
    if camp['release_sha256'] != release_pin or archive.digest(RELEASE/'freeze.sha256') != release_pin:
        raise ValueError('release pin mismatch')
    subprocess.run(['sha256sum', '-c', 'freeze.sha256', '--quiet'], cwd=RELEASE, check=True)
    match = re.fullmatch(r'chain-(0|[1-9][0-9]*)', chain.name)
    if not match:
        raise ValueError('invalid chain path')
    cid = int(match.group(1))
    entry = camp['points'][point.name]
    if cid not in entry['chains']:
        raise ValueError('unregistered chain')
    meta, source, _, _ = analysis._load(chain)
    cfg = meta['config']
    if cfg != dict(entry['cfg'], chain_id=cid) or cfg['trace'] != 1:
        raise ValueError('config mismatch or full trace not present')
    if any(source[k] != camp[k] for k in ('binary_sha256', 'blas_sha256')):
        raise ValueError('unexpected executable or BLAS')
    attempt = source['attempt']
    if not re.fullmatch(r'[0-9a-f]{32}', attempt):
        raise ValueError('invalid final attempt')
    record = json.loads((chain/'logs'/(attempt+'.json')).read_text())
    total = cfg['warmup'] + 3*cfg['block_length']*cfg['measure_every']
    if (record['status'] != 'COMPLETE' or record['exit_code'] != 0 or
        record['attempt_id'] != attempt or record['snapshot'] != release_pin or
        record['config_sha256'] != entry['config_sha256'] or
        any(record[k] != source[k] for k in ('run_id', 'binary_sha256', 'blas_sha256')) or
        int(record['slurm']['ARRAY_TASK_ID']) != cid or
        record['solver']['sweeps'] != total or
        record['solver']['measurements'] != 3*cfg['block_length']):
        raise ValueError('final attempt identity or completion failed')
    job = record['slurm']['JOB_ID']
    if not re.fullmatch(r'[0-9]+', job):
        raise ValueError('invalid job identifier')
    audit_path = point/'audit'/(job+'.log')
    audit_text = audit_path.read_text()
    if re.findall(r'(?m)^exit=([0-9]+)(?:\s|$)', audit_text) != ['0']:
        raise ValueError('missing or failed worker exit audit')
    submit = []
    for path in (point/'audit').glob('*.json'):
        candidate = json.loads(path.read_text())
        submit.append((path, candidate))
    submit_path, job_identity = verify_submission_identity(
        audit_text, job, cid, submit, release_pin, entry['config_sha256'])
    return meta, source, camp, campaign_path, audit_path, submit_path, job_identity


def prepare(chain, dest, campaign_pin, release_pin):
    chain = Path(chain)
    if chain.resolve(strict=True) != chain or not chain.is_dir():
        raise ValueError('chain must be a canonical existing directory')
    if PILOT_ROOT not in chain.parents or chain.parent.parent.name not in ('pilot_first',) and not (
        chain.parent.parent.parent.name == 'pilot_remaining' and
        re.fullmatch(r'batch_[0-9]{2}', chain.parent.parent.name)):
        raise ValueError('source outside the registered pilot campaign')
    dest = Path(dest)
    if dest.is_absolute() is False or dest.parent.resolve(strict=True) != dest.parent or STAGING not in dest.parents:
        raise ValueError('destination must be new and beneath pilot archive_staging')
    if os.path.lexists(dest) or os.path.lexists(str(dest)+'.verified.json'):
        raise FileExistsError(dest)
    if not all(re.fullmatch(r'[0-9a-f]{64}', p) for p in (campaign_pin, release_pin)):
        raise ValueError('pins must be full SHA256 values')
    # Blocks an actual run or a concurrently-started resume. Source remains untouched.
    lockfile = chain/'launch.lock'
    if not lockfile.is_file() or lockfile.is_symlink():
        raise ValueError('missing real launch lock')
    # Linux NFS requires a write-capable descriptor for an exclusive flock.
    # r+b neither truncates nor writes to the lock file.
    with lockfile.open('r+b') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        meta, source, camp, campaign_path, audit_path, submit_path, job_identity = check_registration(chain, campaign_pin, release_pin)
        raw_receipt, raw = archive.generation(chain)
        total = 3*meta['config']['block_length']
        if raw_receipt['sha256'] != source['checkpoint_sha256'] or 'field_sha256' not in raw:
            raise ValueError('unbound checkpoint or missing field hashes')
        before_checkpoint = checked_file_tree(chain/'checkpoints')
        before_other = checked_file_tree(chain/'logs')
        compact.compact(chain, dest, top_k=total)
        # The launcher checks archive markers before *and* after acquiring this
        # lock. A future atomic directory exchange must retain the same inode so
        # a launcher that raced the first check cannot pass a different lock.
        os.link(lockfile, dest/'launch.lock', follow_symlinks=False)
        a, b = lockfile.stat(), (dest/'launch.lock').stat()
        if (a.st_dev, a.st_ino) != (b.st_dev, b.st_ino):
            raise ValueError('archive launch lock must be the original inode')
        receipt, data = archive.generation(dest)
        desc = json.loads((dest/'summary.json').read_text())['original']
        if receipt != raw_receipt or set(desc) != set(raw):
            raise ValueError('receipt or raw array inventory mismatch')
        if not np.array_equal(data['sample_indices'], np.arange(total, dtype='<i4')):
            raise ValueError('not every measurement retained')
        if set(OMITTED)-set(raw):
            raise ValueError('expected checkpoint state arrays absent')
        for name, arr in raw.items():
            d = desc[name]
            if d != dict(dtype=arr.dtype.str, shape=list(arr.shape), sha256=digest_array(arr)):
                raise ValueError('original array digest mismatch: '+name)
            if name in OMITTED:
                continue
            if name == 'accepted':
                restored = np.unpackbits(data['accepted_bits'], axis=-1, count=arr.shape[1])
            else:
                key = 'sample_'+name if name in MEASUREMENT_ARRAYS else name
                if key not in data:
                    raise ValueError('unretained raw array '+name)
                restored = data[key]
            if not same(arr, restored):
                raise ValueError('array differs: '+name)
        if analysis.analyze([chain], total) != analysis.analyze([dest], total):
            raise ValueError('source/archive analysis differs')
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix='.replay-') as tmp:
            result = replay(dest, RELEASE/'build'/'dqcp_cpu_fields', Path(tmp)/'out', top_k=1)
            if (not result['measurement_digests_verified'] or result['measurements'] != total or
                result['final_field_sha256'] != desc['fields']['sha256']):
                raise ValueError('complete trajectory field verification failed')
            evidence = dest/'provenance'
            evidence.mkdir()
            shutil.copyfile(Path(tmp)/'out'/'replay.json', evidence/'replay.json')
        for path, name in ((campaign_path, 'campaign.json'), (audit_path, 'worker-audit.log'),
                           (submit_path, 'submission.json'), (RELEASE/'freeze.sha256', 'release-freeze.sha256'),
                           (RELEASE/'compiler.txt', 'compiler.txt')):
            shutil.copyfile(path, evidence/name)
        if checked_file_tree(chain/'checkpoints') != before_checkpoint or checked_file_tree(chain/'logs') != before_other:
            raise ValueError('source changed during verification')
        report = dict(schema='pilot-full-observation-verification/1',
            created_utc=datetime.now(timezone.utc).isoformat(), source=str(chain), archive=str(dest),
            campaign_sha256=campaign_pin, release_sha256=release_pin,
            binary_sha256=source['binary_sha256'], blas_sha256=source['blas_sha256'],
            decoder_sha256=archive.digest(RELEASE/'build'/'dqcp_cpu_fields'),
            slurm_identity=job_identity,
            chain_identity={k:source[k] for k in ('root_seed','task_id','chain_id','run_id','attempt',
                                                   'checkpoint_sha256','input_sha256')},
            source_checkpoint_files=before_checkpoint, source_log_files=before_other,
            archive_files=checked_file_tree(dest), measurements=total,
            shared_launch_lock=dict(device=a.st_dev, inode=a.st_ino),
            verification='all raw arrays retained except original fields and continuation state; all field SHA and final field replayed',
            limitation='archive is analysis-only and cannot resume; frozen release and BLAS must be retained; no file was deleted')
        manifest = Path(str(dest)+'.verified.json')
        with manifest.open('x', encoding='utf8') as out:
            json.dump(report, out, sort_keys=True, indent=2, allow_nan=False)
            out.write('\n'); out.flush(); os.fsync(out.fileno())
        print(json.dumps({'archive':str(dest), 'manifest':str(manifest),
                          'manifest_sha256':archive.digest(manifest), 'measurements':total}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('chain'); p.add_argument('destination')
    p.add_argument('--campaign-sha256', required=True); p.add_argument('--release-sha256', required=True)
    args = p.parse_args()
    prepare(args.chain, args.destination, args.campaign_sha256, args.release_sha256)
