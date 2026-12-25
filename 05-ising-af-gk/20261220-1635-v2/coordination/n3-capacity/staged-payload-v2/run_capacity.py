"""Single allocated synthetic attempt; never imports experiment code."""
import hashlib
import importlib
import json
import math
import os
from pathlib import Path
import socket
import subprocess
import sys
import traceback
from datetime import datetime, timezone

BASE = Path(__file__).resolve().parent
PYTHON = '/nfs/work/researcher/ising_af_gk_v2_20261220_ops/runtime/bin/python'
NODE = 'example-node-384-0'
PYTHON_SHA256 = '1143733d3cbc738039e938d5875bb694641cf898f4f39f22c956e5b4d974c278'
THREADS = ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
           'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n'); stream.flush(); os.fsync(stream.fileno())


def main():
    os.umask(0o077)
    out = BASE/'private/attempt'
    out.mkdir(mode=0o700, exist_ok=False)
    identity = dict(kind='nonphysical_random_shape_capacity', started_utc=now(),
                    job=os.getenv('SLURM_JOB_ID'), host=socket.gethostname(),
                    node=os.getenv('SLURMD_NODENAME'), affinity=sorted(os.sched_getaffinity(0)))
    write(out/'STARTED.json', identity)
    success = False
    try:
        if (identity['node'] != NODE or identity['host'].split('.')[0] != NODE
                or not str(identity['job']).isdecimal() or len(identity['affinity']) != 1
                or os.getenv('SLURM_CPUS_PER_TASK') != '1'
                or os.getenv('SLURM_RESTART_COUNT', '0') != '0'
                or os.getenv('SLURM_ARRAY_TASK_ID')
                or any(os.getenv(k) != '1' for k in THREADS)):
            raise RuntimeError('allocation or thread identity mismatch')
        if digest(BASE/'SHA256SUMS') != os.environ['CAPACITY_INVENTORY_SHA256']:
            raise RuntimeError('external inventory digest mismatch')
        sources = list((BASE/'source').iterdir())
        if ({p.name for p in sources} != {'bench.py', 'checks.py'}
                or any(p.is_symlink() or not p.is_file() for p in sources)):
            raise RuntimeError('synthetic source root must contain exactly two regular files')
        for line in (BASE/'SHA256SUMS').read_text().splitlines():
            expected, name = line.split('  ', 1)
            path = BASE/name
            if path.is_symlink() or BASE not in path.resolve().parents or digest(path) != expected:
                raise RuntimeError('frozen capacity file mismatch')
        record = json.loads((BASE/'runtime-inventory.json').read_text())
        if (sys.executable != PYTHON or record['executable'] != PYTHON
                or digest(Path(PYTHON)) != PYTHON_SHA256 or sys.version != record['python']
                or (Path(PYTHON).parent.parent/'pyvenv.cfg').read_text() != record['pyvenv_config']):
            raise RuntimeError('runtime interpreter identity mismatch')
        actual = {}
        for name, expected in record['modules'].items():
            module = importlib.import_module(name)
            actual[name] = dict(version=module.__version__, path=module.__file__)
            if actual[name] != expected:
                raise RuntimeError('runtime module identity mismatch')
        pths = list((Path(PYTHON).parent.parent/'lib').glob('python*/site-packages/*.pth'))
        matched = [str(path) for path in pths if digest(path) == record['pth_sha256']]
        if len(matched) != 1:
            raise RuntimeError('runtime pth identity mismatch')
        write(out/'runtime.json', dict(executable=sys.executable, python=sys.version,
              interpreter_sha256=PYTHON_SHA256, modules=actual, pth=matched,
              inventory_sha256=digest(BASE/'runtime-inventory.json'), flags=str(sys.flags)))
        for label, argv in (
                ('checks', [str(BASE/'source/checks.py')]),
                ('benchmark', [str(BASE/'source/bench.py'), NODE, str(out/'benchmark.json')])):
            started = now()
            with (out/(label+'.stdout')).open('xb') as stdout, (out/(label+'.stderr')).open('xb') as stderr:
                proc = subprocess.run([PYTHON, '-B', '-E', '-s', *argv],
                                      cwd=BASE/'source', stdout=stdout, stderr=stderr)
            write(out/(label+'-process.json'), dict(started_utc=started, finished_utc=now(),
                                                    returncode=proc.returncode))
            if proc.returncode:
                raise RuntimeError(label+' process failed')
        result = json.loads((out/'benchmark.json').read_text())
        if not math.isfinite(result['wall']) or result['wall'] <= 0 or result['peak_rss_KiB'] <= 0:
            raise RuntimeError('invalid benchmark wall or RSS')
        success = True
    except BaseException:
        with (out/'exception.private').open('x') as stream:
            stream.write(traceback.format_exc()); stream.flush(); os.fsync(stream.fileno())
        raise
    finally:
        write(out/'TERMINATION.json', dict(completed=success, finished_utc=now(),
              job=identity['job'], node=identity['node'], benchmark_exists=(out/'benchmark.json').exists()))


if __name__ == '__main__':
    main()
