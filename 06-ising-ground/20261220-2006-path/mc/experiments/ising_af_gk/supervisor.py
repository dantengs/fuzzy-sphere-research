"""Linux isolated role launcher. Private scheduler fallback required.

The independently authenticated role manifest binds process_limits for both
roles (positive integer wall_seconds, stdout_bytes and stderr_bytes).
No defaults. Caps apply to the child group from launch through pipe EOF and
exit. Cleanup may use five additional seconds. The scheduler must bound
setup, filesystem stalls, group escape and supervisor death. No nested
sessions or daemonization within workers. Python source hashes in the
receipt identify the subset for external origin checks, not proof of load.
Read-only snapshots, runtime provenance and the actual Julia invocation
must be independently verified against the frozen deployment inventory.
"""
import hashlib
import json
import os
from pathlib import Path
import resource
import re
import selectors
import signal
import socket
import stat
import subprocess
import sys
import time
import traceback


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(folder):
    return {p.name: digest(p) for p in folder.iterdir() if p.is_file()}


def allocation(env):
    job = env['SLURM_JOB_ID']
    task = env.get('SLURM_ARRAY_TASK_ID')
    expected = job if task is None else env['SLURM_ARRAY_JOB_ID']+'_'+task
    if not job.isdecimal() or env['GK_JOB'] != expected:
        raise ValueError('unbound scheduler identity')
    return {k: env.get('SLURM_'+k) for k in (
        'JOB_ID', 'ARRAY_JOB_ID', 'ARRAY_TASK_ID', 'CPUS_PER_TASK', 'JOB_CPUS_PER_NODE',
        'MEM_PER_NODE', 'MEM_PER_CPU', 'NTASKS', 'JOB_NODELIST', 'STEP_ID')}


def sync_parent(path):
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError('duplicate metadata field')
    return result


def absolute(value):
    if not isinstance(value, str):
        raise ValueError('runtime path type')
    path = Path(value)
    if not path.is_absolute() or '..' in path.parts or str(path) != value:
        raise ValueError('canonical absolute runtime path required')
    return path


def runtime_digest(path):
    if path.resolve(strict=True) != path:
        raise ValueError('runtime file path must be resolved')
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    with os.fdopen(fd, 'rb') as stream:
        before = os.fstat(stream.fileno())
        if not stat.S_ISREG(before.st_mode):
            raise ValueError('regular runtime file required')
        value = hashlib.sha256()
        for block in iter(lambda: stream.read(1048576), b''):
            value.update(block)
        after = os.fstat(stream.fileno())
    signature = lambda s: (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)
    if signature(before) != signature(after) or signature(after) != signature(path.stat()):
        raise ValueError('runtime file changed during validation')
    return value.hexdigest()


def checked_metadata(item):
    if (not isinstance(item, dict) or set(item) != {'path', 'sha256'}
            or not isinstance(item['sha256'], str)
            or re.fullmatch('[0-9a-f]{64}', item['sha256']) is None):
        raise ValueError('runtime metadata reference')
    path = absolute(item['path'])
    if runtime_digest(path) != item['sha256']:
        raise ValueError('runtime metadata digest')
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != item['sha256']:
        raise ValueError('runtime metadata changed')
    return json.loads(data, object_pairs_hook=unique)


def ed_backend(manifest, root):
    """Validate only bytes/paths; never execute Julia or interpret scientific data."""
    if manifest['role'] != 'ed':
        if 'ed_backend' in manifest:
            raise ValueError('ED runtime cannot be attached to MC')
        return {}, None
    backend = manifest['ed_backend']
    if (not isinstance(backend, dict)
            or set(backend) != {'schema', 'runtime_inventory', 'file_manifest', 'env', 'argv', 'assets'}
            or backend['schema'] != 'ed-julia-backend/1'):
        raise ValueError('ED backend schema')
    names = {'sealed.py', 'formal.py', 'formal.jl', 'sector_contract.py', 'CONTRACT.md'}
    if (set(manifest['sources']) != names | {'supervisor.py'}
            or backend['assets'] != {name: manifest['sources'][name] for name in names}):
        raise ValueError('formal ED source assets')
    for name in names:
        if runtime_digest(root/name) != backend['assets'][name]:
            raise ValueError('formal ED asset bytes')
    env = backend['env']
    fixed = dict(JULIA_LOAD_PATH='@:@stdlib', JULIA_PKG_OFFLINE='true',
                 JULIA_NUM_THREADS='1', JULIA_PKG_PRECOMPILE_AUTO='0')
    paths = {'ED_JULIA', 'ED_PROJECT', 'JULIA_DEPOT_PATH'}
    if (not isinstance(env, dict) or set(env) != set(fixed) | paths
            or any(env[name] != value for name, value in fixed.items())):
        raise ValueError('ED environment whitelist')
    julia, project, depot = (absolute(env[name]) for name in ('ED_JULIA', 'ED_PROJECT', 'JULIA_DEPOT_PATH'))
    if os.pathsep in str(depot):
        raise ValueError('multiple depot paths')
    if julia.name != 'julia' or julia.parent.name != 'bin':
        raise ValueError('Julia executable layout')
    roots = (julia.parent.parent, project, depot)
    if (any(not path.is_dir() or path.resolve(strict=True) != path for path in roots)
            or any(a == b or a in b.parents or b in a.parents for i, a in enumerate(roots) for b in roots[i+1:])):
        raise ValueError('distinct immutable runtime roots')
    argv = [str(julia), '--startup-file=no', '--history-file=no', '--compiled-modules=no',
            '--threads=1', '--project='+str(project), str(root/'formal.jl')]
    if backend['argv'] != argv:
        raise ValueError('ED command binding')
    inventory = checked_metadata(backend['runtime_inventory'])
    if (inventory.get('schema') != 'fuzzified-runtime-inventory/1'
            or inventory.get('file_manifest') != backend['file_manifest']):
        raise ValueError('runtime inventory binding')
    index = checked_metadata(backend['file_manifest'])
    if (set(index) != {'schema', 'files', 'symlinks'} or index['schema'] != 'runtime-file-bindings/1'
            or not isinstance(index['files'], dict) or not index['files']
            or not isinstance(index['symlinks'], dict) or set(index['files']) & set(index['symlinks'])):
        raise ValueError('runtime file inventory schema')
    files, links = index['files'], index['symlinks']
    for name, expected in files.items():
        if (not isinstance(expected, str) or re.fullmatch('[0-9a-f]{64}', expected) is None
                or runtime_digest(absolute(name)) != expected):
            raise ValueError('runtime file bytes')
    for name, target in links.items():
        path = absolute(name)
        if (not isinstance(target, str) or not target or not path.is_symlink()
                or path.parent.resolve(strict=True) != path.parent or os.readlink(path) != target):
            raise ValueError('runtime symlink binding')
        resolved = path.resolve(strict=True)
        if (not (resolved.is_file() or resolved.is_dir())
                or (resolved.is_file() and str(resolved) not in files)
                or (resolved.is_dir() and not any(resolved == base or base in resolved.parents for base in roots))):
            raise ValueError('unbound runtime symlink target')
    expected_files = {str(julia), str(project/'Project.toml'), str(project/'Manifest.toml')}
    if not expected_files.issubset(files):
        raise ValueError('runtime executable/project not indexed')
    actual_files, actual_links = set(), set()
    def fail_walk(error):
        raise error
    for base in roots:
        for directory, dirs, leaves in os.walk(base, followlinks=False, onerror=fail_walk):
            for name in dirs+leaves:
                path = Path(directory)/name
                if path.is_symlink():
                    actual_links.add(str(path))
                elif path.is_file():
                    actual_files.add(str(path))
                elif not path.is_dir():
                    raise ValueError('special runtime entry')
    inside = lambda name: any(base in absolute(name).parents for base in roots)
    if actual_files != {name for name in files if inside(name)} or actual_links != {name for name in links if inside(name)}:
        raise ValueError('runtime root inventory changed')
    binding = hashlib.sha256(json.dumps(backend, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()
    evidence = dict(schema='ed-julia-backend-checked/1', binding_sha256=binding,
                    runtime_inventory_sha256=backend['runtime_inventory']['sha256'],
                    file_manifest_sha256=backend['file_manifest']['sha256'],
                    files=len(files), symlinks=len(links))
    return dict(env), evidence


def limits_for(manifest):
    limits = manifest['process_limits']
    if (not isinstance(limits, dict)
            or set(limits) != {'wall_seconds', 'stdout_bytes', 'stderr_bytes'}
            or any(type(v) is not int or v <= 0 for v in limits.values())):
        raise ValueError('invalid process limits')
    return limits


def guarded(cmd, root, env, limits, key_fd):
    """Bound both private pipes and the whole worker group, including inherited pipes."""
    deadline = time.monotonic() + limits['wall_seconds']
    buffers = [bytearray(), bytearray()]
    child = None
    violation = None
    interrupted = []

    def stop(signum, frame):
        interrupted.append(signum)

    saved = {s: signal.signal(s, stop) for s in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP)}
    try:
        child = subprocess.Popen(cmd, env=env, cwd=root, pass_fds=(key_fd,),
                                 start_new_session=True, stdin=subprocess.DEVNULL,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        with selectors.DefaultSelector() as selector:
            selector.register(child.stdout, selectors.EVENT_READ, (0, 'stdout_bytes'))
            selector.register(child.stderr, selectors.EVENT_READ, (1, 'stderr_bytes'))
            while True:
                remaining = deadline - time.monotonic()
                if interrupted or remaining <= 0:
                    violation = 'signal' if interrupted else 'wall_seconds'
                    break
                if not selector.get_map():
                    try:
                        child.wait(timeout=min(.1, remaining))
                    except subprocess.TimeoutExpired:
                        continue
                    try:
                        os.killpg(child.pid, 0)
                    except ProcessLookupError:
                        break
                    violation = 'surviving descendants'
                    break
                for key, _ in selector.select(min(.1, remaining)):
                    i, name = key.data
                    space = limits[name] - len(buffers[i])
                    chunk = os.read(key.fd, min(65536, space+1))
                    if not chunk:
                        selector.unregister(key.fileobj)
                    elif len(chunk) > space:
                        buffers[i].extend(chunk[:space])
                        violation = name
                        break
                    else:
                        buffers[i].extend(chunk)
                if violation:
                    break
    finally:
        try:
            if child is not None:
                if violation or child.returncode is None:
                    try:
                        os.killpg(child.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    child.wait(timeout=5)
                child.stdout.close()
                child.stderr.close()
        finally:
            os.close(key_fd)
            for sig, handler in saved.items():
                signal.signal(sig, handler)
    return child.returncode, bytes(buffers[0]), bytes(buffers[1]), violation


def launch():
    from cryptography.fernet import Fernet
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    with os.fdopen(3, 'rb') as f:
        secret = f.read(45)
    r, w = os.pipe()
    if r != 3:
        raise RuntimeError('fd 3 not reserved')
    os.write(w, secret)
    os.close(w)
    box = Fernet(secret)
    manifest, receipt = map(Path, sys.argv[1:])
    with receipt.open('xb') as log:
        sync_parent(receipt)

        def event(**data):
            log.write(box.encrypt(json.dumps(dict(time=time.time(), **data)).encode())+b'\n')
            log.flush()
            os.fsync(log.fileno())

        try:
            rid = os.environ['GK_MANIFEST']
            raw = manifest.read_bytes()
            if hashlib.sha256(raw).hexdigest() != rid or len(secret) != 44:
                raise ValueError
            m = json.loads(raw.decode('utf8'), object_pairs_hook=unique)
            event(run=rid, host=socket.gethostname(), job=os.environ['GK_JOB'],
                  allocation=allocation(os.environ), executable=sys.executable,
                  version=sys.version, interpreter_sha256=digest(Path(sys.executable)))
            root = Path(__file__).resolve().parent
            target = Path(m['target'])
            role = m['role']
            if (any(p.is_symlink() or not p.is_file() for p in root.iterdir())
                    or m['entry'] != ('sealed.py' if role == 'ed' else 'workflow.py')
                    or role not in ('mc', 'ed') or not target.is_absolute() or target.exists()
                    or inventory(root) != m['sources'] or Path(sys.executable) != Path(m['python'])
                    or not all(m[k] for k in ('attempt', 'image', 'config', 'key_id', 'submitted'))
                    or m['entry'] not in m['sources'] or Path(m['entry']).name != m['entry']):
                raise ValueError
            if role == 'mc' and set(m['sources']) != {
                    'supervisor.py', 'workflow.py', 'sampler.py', 'model.py',
                    'spectrum.py', 'transport.py', 'estimator.py'}:
                raise ValueError('MC source snapshot')
            env = dict(GK_PRIVATE_PIPE='yes', GK_MANIFEST=rid, OPENBLAS_NUM_THREADS='1',
                       OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONNOUSERSITE='1',
                       PATH=os.defpath)
            backend_env, backend_evidence = ed_backend(m, root)
            env.update(backend_env)
            cmd = [sys.executable, '-B', '-E', '-s', str(root/m['entry']),
                   'authorized-'+role, str(target)]
            limits = limits_for(m)
            starting = dict(stage='starting', process_limits=limits,
                            python_sources={k:v for k,v in m['sources'].items() if k.endswith('.py')})
            if backend_evidence is not None:
                starting['ed_backend'] = backend_evidence
            event(**starting)
            start = time.monotonic()
            code, stdout, stderr, violation = guarded(cmd, root, env, limits, r)
            elapsed = time.monotonic()-start
            if target.is_dir():
                sync_parent(target)
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            event(exit=code, limit_violation=violation, child_wall=elapsed, cpu=usage.ru_utime+usage.ru_stime,
                  rss=usage.ru_maxrss, stdout=stdout.hex(), stderr=stderr.hex(),
                  files=inventory(target) if target.is_dir() else {})
            return violation is None and code == 0 and stdout.strip() == b'{"process":"sealed"}'
        except BaseException:
            event(error=traceback.format_exc())
            raise


if __name__ == '__main__':
    try:
        ok = launch()
    except BaseException:
        # Scheduler stderr is private and independent of worker storage.
        traceback.print_exc()
        ok = False
    print('{"process":"sealed"}' if ok else '{"process":"failed"}')
    sys.exit(0 if ok else 1)
