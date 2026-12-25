"""Restore the pinned NAS runtime into a new work directory and verify a replay.

The `stage` phase reads NAS and writes a brand-new directory only. The `replay`
phase must run on a compute node with the restored source on sys.path. It uses
the existing Python environment and system libraries, so this is a relocation
test, not a self-contained-environment or cross-platform reproducibility claim.
No source, checkpoint, backup, or existing directory is removed or modified.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import uuid

BACKUP = Path('/archive/dqcp_pilot_runtime_20261212_3nsoqfnx')
BACKUP_PIN = '256a806d0e00be78795bfad29c76a5ec54b96191ddb1be90368aa56382d984f0'
FREEZE_PIN = '6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280'
DECODER_PIN = 'da4a381ea3fcb9ea7d1bb6a29b6d3db3c9844c37d7ca38fb89bc0408cf7d2dbf'
BLAS_ORIGINAL = '/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so'
BLAS_PIN = '06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b'
ROOT = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_staging')
CHAIN = ROOT/'validation'/'n8g1_theta13p76_chain0_v2'
CHAIN_PIN = '2da033e7d2bcb43de51c61e0df46b06b24adaafea2f43d005f512f6b58a1c5cb'


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(4*1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def write_new(path, obj):
    with Path(path).open('x', encoding='utf-8') as f:
        json.dump(obj, f, sort_keys=True, indent=2, allow_nan=False)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())


def checked_rel(text):
    p = PurePosixPath(text)
    if p.is_absolute() or not p.parts or any(k in ('', '.', '..') for k in p.parts):
        raise ValueError('unsafe relative path: '+text)
    return p


def verify_backup_manifest():
    raw = (BACKUP/'MANIFEST.json').read_bytes()
    if hashlib.sha256(raw).hexdigest() != BACKUP_PIN:
        raise ValueError('untrusted NAS manifest')
    manifest = json.loads(raw)
    if manifest['release_freeze_sha256'] != FREEZE_PIN:
        raise ValueError('unexpected original release')
    if manifest['absolute_blas_mapping'] != {BLAS_ORIGINAL: 'runtime/'+Path(BLAS_ORIGINAL).name}:
        raise ValueError('unexpected original BLAS mapping')
    return raw, manifest


def verify_copy(root, manifest):
    seen = set()
    for item in manifest['files']:
        rel = checked_rel(item['path'])
        if rel.parts[0] not in ('release', 'runtime') or str(rel) in seen:
            raise ValueError('duplicate or unapproved backup member')
        seen.add(str(rel))
        f = root.joinpath(*rel.parts)
        if not f.is_file() or f.is_symlink() or f.stat().st_size != item['size'] or digest(f) != item['sha256']:
            raise ValueError('restored member mismatch: '+str(rel))
    actual = set()
    for top in ('release', 'runtime'):
        for path in (root/top).rglob('*'):
            if path.is_symlink():
                raise ValueError('unexpected symlink in restore')
            if path.is_file():
                actual.add(path.relative_to(root).as_posix())
            elif not path.is_dir():
                raise ValueError('unexpected nonregular restore member')
    if actual != seen:
        raise ValueError('restored tree contains unexpected or missing files')
    if digest(root/'release'/'freeze.sha256') != FREEZE_PIN:
        raise ValueError('original freeze bytes changed')
    if digest(root/'release'/'build'/'dqcp_cpu_fields') != DECODER_PIN:
        raise ValueError('wrong restored decoder')
    if digest(root/'runtime'/Path(BLAS_ORIGINAL).name) != BLAS_PIN:
        raise ValueError('wrong restored BLAS')
    return len(seen)


def verify_mapped_freeze(root):
    """Verify original manifest bytes without accessing its absolute BLAS path."""
    lines = (root/'release'/'freeze.sha256').read_text(encoding='utf-8').splitlines()
    seen = set(); absolute = 0
    for line in lines:
        if not re.fullmatch(r'[0-9a-f]{64}  .+', line):
            raise ValueError('malformed freeze entry')
        want, name = line[:64], line[66:]
        if name in seen:
            raise ValueError('duplicate freeze member')
        seen.add(name)
        if name.startswith('/'):
            if name != BLAS_ORIGINAL:
                raise ValueError('unknown absolute freeze path')
            path = root/'runtime'/Path(name).name
            absolute += 1
        else:
            rel = checked_rel(name)
            path = root/'release'/Path(*rel.parts)
        if not path.is_file() or path.is_symlink() or digest(path) != want:
            raise ValueError('mapped freeze mismatch: '+name)
    if absolute != 1:
        raise ValueError('expected exactly one absolute BLAS entry')
    return len(lines)


def verify_archive():
    proof = Path(str(CHAIN)+'.verified.json')
    if digest(proof) != CHAIN_PIN:
        raise ValueError('untrusted chain verification record')
    record = json.loads(proof.read_text(encoding='utf-8'))
    if record['archive'] != str(CHAIN) or record['release_sha256'] != FREEZE_PIN or record['measurements'] != 360:
        raise ValueError('wrong verified chain identity')
    actual = set()
    for path in CHAIN.rglob('*'):
        if path.is_symlink():
            raise ValueError('unexpected symlink in chain archive')
        if path.is_file():
            actual.add(path.relative_to(CHAIN).as_posix())
        elif not path.is_dir():
            raise ValueError('unexpected nonregular archive member')
    if actual != set(record['archive_files']):
        raise ValueError('unexpected or missing archived chain files')
    for name, spec in record['archive_files'].items():
        rel = checked_rel(name); path = CHAIN.joinpath(*rel.parts)
        if not path.is_file() or path.is_symlink() or path.stat().st_size != spec['bytes'] or digest(path) != spec['sha256']:
            raise ValueError('archived chain file mismatch: '+name)
    return record


def stage():
    raw, manifest = verify_backup_manifest()
    verify_archive()
    root = ROOT/('runtime_restore_probe_'+uuid.uuid4().hex[:12])
    root.mkdir(mode=0o700, exist_ok=False)
    # Copy only manifest members; preserve executable mode and check source and
    # destination independently. Original backup remains untouched.
    seen = set()
    for item in manifest['files']:
        rel = checked_rel(item['path'])
        if rel.parts[0] not in ('release', 'runtime') or str(rel) in seen:
            raise ValueError('invalid backup member')
        seen.add(str(rel))
        src = BACKUP.joinpath(*rel.parts); dst = root.joinpath(*rel.parts)
        if not src.is_file() or src.is_symlink() or digest(src) != item['sha256']:
            raise ValueError('NAS source mismatch: '+str(rel))
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst, follow_symlinks=False)
        if digest(dst) != item['sha256']:
            raise ValueError('copy mismatch: '+str(rel))
    (root/'backup-manifest.json').write_bytes(raw)
    shutil.copy2(Path(__file__), root/'probe.py')
    files = verify_copy(root, manifest)
    freeze_entries = verify_mapped_freeze(root)
    write_new(root/'stage.json', dict(schema='runtime-restore-probe/1', status='STAGED_ONLY',
        backup=str(BACKUP), backup_manifest_sha256=BACKUP_PIN, freeze_sha256=FREEZE_PIN,
        mapped_absolute_blas={BLAS_ORIGINAL: str(root/'runtime'/Path(BLAS_ORIGINAL).name)},
        restored_files=files, mapped_freeze_entries=freeze_entries,
        decoder_sha256=DECODER_PIN, archive=str(CHAIN), archive_record_sha256=CHAIN_PIN,
        probe_sha256=digest(root/'probe.py'),
        limitations=['No system libraries or Python environment were restored.',
                     'Mapped BLAS is verified by hash but is not used by field decoder.',
                     'The original freeze file is never rewritten.']))
    print(json.dumps(dict(root=str(root), stage_sha256=digest(root/'stage.json'),
                          files=files, freeze_entries=freeze_entries)))


def replay_restored(root, expected_stage):
    root = Path(root)
    if root.resolve(strict=True) != root or root.parent != ROOT or not root.name.startswith('runtime_restore_probe_'):
        raise ValueError('invalid isolated restore directory')
    if digest(root/'stage.json') != expected_stage:
        raise ValueError('untrusted stage report')
    stage_info = json.loads((root/'stage.json').read_text(encoding='utf-8'))
    if digest(root/'probe.py') != stage_info['probe_sha256']:
        raise ValueError('probe script changed')
    raw = (root/'backup-manifest.json').read_bytes()
    if hashlib.sha256(raw).hexdigest() != BACKUP_PIN:
        raise ValueError('restored manifest mismatch')
    manifest = json.loads(raw)
    verify_copy(root, manifest); verify_mapped_freeze(root)
    chain_record = verify_archive()
    os.environ.pop('LD_LIBRARY_PATH', None)
    os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    sys.path.insert(0, str(root/'release'/'src'))
    from frontend import archive
    from validation.replay import replay
    module = Path(archive.__file__).resolve()
    if root/'release'/'src' not in module.parents:
        raise ValueError('import did not use restored release')
    decoder = root/'release'/'build'/'dqcp_cpu_fields'
    blas = root/'runtime'/Path(BLAS_ORIGINAL).name
    env = {'LC_ALL':'C', 'PATH':'/usr/bin:/bin'}
    decoder_ldd = subprocess.run(['ldd', str(decoder)], env=env, check=True, text=True, capture_output=True).stdout
    blas_ldd = subprocess.run(['ldd', str(blas)], env=env, check=True, text=True, capture_output=True).stdout
    if 'not found' in decoder_ldd or 'not found' in blas_ldd or str(root/'runtime') not in blas_ldd:
        raise ValueError('restored dynamic library check failed')
    if '/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/' in blas_ldd:
        raise ValueError('BLAS resolved old runtime dependency')
    result = replay(CHAIN, decoder, root/'field-replay', top_k=1)
    if (result['decoder_sha256'] != DECODER_PIN or result['measurements'] != 360 or
            not result['measurement_digests_verified'] or
            result['source_sha256'] != chain_record['chain_identity']['input_sha256']):
        raise ValueError('restored replay verification failed')
    verify_archive(); verify_copy(root, manifest); verify_mapped_freeze(root)
    write_new(root/'result.json', dict(schema='runtime-restore-probe-result/1', status='PASS',
        node=os.uname().nodename, job=os.getenv('SLURM_JOB_ID'),
        restored_source=str(module), restored_decoder=str(decoder), decoder_sha256=digest(decoder),
        restored_blas=str(blas), blas_sha256=digest(blas), blas_used_by_replay=False,
        input_archive=str(CHAIN), input_archive_verification_sha256=CHAIN_PIN,
        initial_stage_sha256=expected_stage, backup_manifest_sha256=BACKUP_PIN,
        freeze_sha256=FREEZE_PIN, measurements=result['measurements'],
        all_measurement_field_hashes_verified=result['measurement_digests_verified'],
        final_field_sha256=result['final_field_sha256'], decoder_ldd=decoder_ldd, blas_ldd=blas_ldd,
        python=sys.version, python_executable=sys.executable,
        limitations=['Uses the pre-existing Python environment and node system libraries.',
                     'Field replay consumes archived acceptance decisions; it is not a new full Monte Carlo simulation.',
                     'BLAS dependency resolution and hash checked, but BLAS was not used in field replay.',
                     'A single N8 chain cannot establish N24 or cross-platform reproducibility.']))
    print(json.dumps(dict(result=str(root/'result.json'), result_sha256=digest(root/'result.json'))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='mode', required=True)
    sub.add_parser('stage')
    run = sub.add_parser('replay')
    run.add_argument('root'); run.add_argument('--stage-sha256', required=True)
    args = parser.parse_args()
    if args.mode == 'stage':
        stage()
    else:
        replay_restored(args.root, args.stage_sha256)
