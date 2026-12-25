#!/usr/bin/env python3
"""Create a new, independently verified NAS copy of the pilot runtime.

Run on the cluster login node.  Never deletes or overwrites source files.
The directory is visibly incomplete until all source and destination files
have been hashed and read back.  This is an evidence bundle, not a claim that
the program is portable to arbitrary systems.
"""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

RELEASE = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/release')
RUNTIME = Path('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime')
NAS_ROOT = Path('/nfs/nas/backup')
EXPECTED_FREEZE = '6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280'
BLAS = 'libscipy_openblas64_-99b71e71.so'
FILES = (BLAS, 'libgfortran-040039e1-0352e75f.so.5.0.0',
         'libquadmath-96973f99-934c22de.so.0.0.0')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def run(argv, cwd=None):
    return subprocess.run(argv, cwd=cwd, text=True, check=True,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE).stdout


def node_environment(node):
    ssh = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=12', node]
    exe = str(RELEASE/'build/dqcp_cpu')
    blas = str(RUNTIME/BLAS)
    exe_ldd = run(ssh + ['ldd', exe])
    blas_ldd = run(ssh + ['ldd', blas])
    deps = set(re.findall(r'=>\s+(/\S+)', exe_ldd+'\n'+blas_ldd))
    deps.update(re.findall(r'^\s*(/\S+)', exe_ldd+'\n'+blas_ldd, flags=re.M))
    if not deps or 'not found' in exe_ldd or 'not found' in blas_ldd:
        raise ValueError('missing dynamic dependency on '+node)
    return {'hostname': run(ssh+['hostname']).strip(),
            'uname': run(ssh+['uname', '-a']).strip(),
            'cpu': run(ssh+['lscpu']),
            'libc_version': run(ssh+['getconf', 'GNU_LIBC_VERSION']).strip(),
            'executable_ldd': exe_ldd, 'blas_ldd': blas_ldd,
            'dependency_sha256': run(ssh+['sha256sum', '--', *sorted(deps)])}


def main():
    if digest(RELEASE/'freeze.sha256') != EXPECTED_FREEZE:
        raise ValueError('unexpected source snapshot')
    run(['sha256sum', '-c', 'freeze.sha256', '--quiet'], cwd=RELEASE)
    if not NAS_ROOT.is_dir() or not os.access(NAS_ROOT, os.W_OK):
        raise ValueError('NAS backup root unavailable or unwritable')
    if any(p.is_symlink() for p in RELEASE.rglob('*')):
        raise ValueError('source snapshot contains symlinks: require separate audit')
    if any((RUNTIME/f).is_symlink() or not (RUNTIME/f).is_file() for f in FILES):
        raise ValueError('runtime files must be ordinary files')

    dest = Path(tempfile.mkdtemp(prefix='dqcp_pilot_runtime_20261212_', dir=NAS_ROOT))
    (dest/'INCOMPLETE').write_text('Do not use until COMPLETE.json exists.\n', encoding='utf8')
    print('NEW_NAS_DIRECTORY', dest, flush=True)
    shutil.copytree(RELEASE, dest/'release', copy_function=shutil.copy2)
    (dest/'runtime').mkdir()
    for f in FILES:
        shutil.copy2(RUNTIME/f, dest/'runtime'/f)

    records = []
    source_paths = [(p, Path('release')/p.relative_to(RELEASE))
                    for p in RELEASE.rglob('*') if p.is_file()]
    source_paths.extend((RUNTIME/f, Path('runtime')/f) for f in FILES)
    for source, relative in sorted(source_paths, key=lambda item: str(item[1])):
        target = dest/relative
        before = digest(source)
        copied = digest(target)
        after = digest(source)
        if before != copied or before != after or source.stat().st_size != target.stat().st_size:
            raise ValueError('source changed or readback mismatch: '+str(source))
        records.append(dict(path=relative.as_posix(), source=str(source),
                            size=target.stat().st_size, sha256=before))

    # The frozen manifest names the BLAS by an absolute work path.  Its bytes
    # are retained unchanged; this explicit mapping is an additional record.
    info = {
        'scope': 'source and binary evidence copy, not a portable environment',
        'release_freeze_sha256': EXPECTED_FREEZE,
        'absolute_blas_mapping': {str(RUNTIME/BLAS): 'runtime/'+BLAS},
        'source_host': run(['hostname']).strip(),
        'uname': run(['uname', '-a']).strip(),
        'cpu': run(['lscpu']),
        'executable_dependencies_login_node': run(['ldd', str(RELEASE/'build/dqcp_cpu')]),
        'blas_dependencies_login_node': run(['ldd', str(RUNTIME/BLAS)]),
        'python': run([sys.executable, '-B', '-c',
                       'import sys,numpy,scipy;print(sys.version);print("numpy",numpy.__version__,numpy.__file__);print("scipy",scipy.__version__,scipy.__file__)']),
        'python_executable_sha256': digest(Path(sys.executable).resolve()),
        'python_packages': run([sys.executable, '-m', 'pip', 'list', '--format=json']),
        'compute_nodes': {node: node_environment(node) for node in
                          ('epyc7j13-256-1', 'epyc7j13-256-2')},
        'limitations': ['The original freeze binds BLAS using an absolute source path.',
                        'System libraries, Python environment and operating system are not bundled.',
                        'Bitwise replay depends on CPU, system libraries, software and numerical path.',
                        'Revalidate benchmark and replay on the intended environment.'],
        'files': records,
    }
    manifest = dest/'MANIFEST.json'
    manifest.write_text(json.dumps(info, indent=2, sort_keys=True)+'\n', encoding='utf8')
    # Verify a fresh parse and a second complete NAS readback, not just copy2.
    reread = json.loads(manifest.read_text(encoding='utf8'))
    for item in reread['files']:
        p = dest/item['path']
        if p.stat().st_size != item['size'] or digest(p) != item['sha256']:
            raise ValueError('second readback mismatch: '+str(p))
    run(['sha256sum', '-c', 'freeze.sha256', '--quiet'], cwd=RELEASE)
    receipt = {'manifest_sha256': digest(manifest), 'files': len(records),
               'bytes': sum(item['size'] for item in records),
               'verified_source_and_two_destination_reads': True}
    with (dest/'COMPLETE.json').open('x', encoding='utf8') as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
        f.write('\n')
    (dest/'INCOMPLETE').unlink()
    print(json.dumps(dict(path=str(dest), **receipt), ensure_ascii=False))


if __name__ == '__main__':
    main()
