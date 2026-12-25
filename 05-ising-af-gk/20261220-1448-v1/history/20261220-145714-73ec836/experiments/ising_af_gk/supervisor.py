"""Linux isolated role launcher. Private scheduler fallback required."""
import hashlib
import json
import os
from pathlib import Path
import resource
import socket
import subprocess
import sys
import time
import traceback


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(folder):
    return {p.name: digest(p) for p in folder.iterdir() if p.is_file()}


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
        def event(**data):
            log.write(box.encrypt(json.dumps(dict(time=time.time(), **data)).encode())+b'\n')
            log.flush()
            os.fsync(log.fileno())

        try:
            rid = os.environ['GK_MANIFEST']
            if digest(manifest) != rid or len(secret) != 44:
                raise ValueError
            m = json.loads(manifest.read_text('utf8'))
            event(run=rid, host=socket.gethostname(), job=os.environ['GK_JOB'])
            root = Path(__file__).resolve().parent
            target = Path(m['target'])
            role = m['role']
            if (role not in ('mc', 'ed') or not target.is_absolute() or target.exists()
                    or inventory(root) != m['sources'] or Path(sys.executable) != Path(m['python'])
                    or not all(m[k] for k in ('attempt', 'image', 'config', 'key_id', 'submitted'))
                    or m['entry'] not in m['sources'] or Path(m['entry']).name != m['entry']):
                raise ValueError
            env = dict(GK_PRIVATE_PIPE='yes', GK_MANIFEST=rid, OPENBLAS_NUM_THREADS='1',
                       OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONNOUSERSITE='1',
                       PATH=os.defpath)
            cmd = [sys.executable, '-B', '-E', '-s', str(root/m['entry']),
                   'authorized-'+role, str(target)]
            event(stage='starting')
            child = subprocess.Popen(cmd, env=env, cwd=root, pass_fds=(3,),
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            os.close(r)
            stdout, stderr = child.communicate()
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            event(exit=child.returncode, cpu=usage.ru_utime+usage.ru_stime,
                  rss=usage.ru_maxrss, stdout=stdout.hex(), stderr=stderr.hex(),
                  files=inventory(target) if target.is_dir() else {})
            return child.returncode == 0 and stdout.strip() == b'{"process":"sealed"}'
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
