"""Fault-injection tests in a fixed dummy directory; never touches pilot chains."""
import fcntl
import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_staging/fault_tests_20261213_v3')
MARKERS = ('summary.npz', 'summary.json', 'COMPLETE')
PHASES = ('journal', 'summary.npz', 'summary.json', 'COMPLETE', 'retire')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fsync_dir(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def worker(case, fail):
    chain, staged = case/'chain-0', case/'archive'
    with (chain/'launch.lock').open('r+b') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with (case/'journal').open('x') as out:
            out.write('dummy only; rollback restores checkpoints\n'); out.flush(); os.fsync(out.fileno())
        fsync_dir(case)
        if fail == 'journal': os._exit(91)
        for name in MARKERS:
            os.link(staged/name, chain/name)  # exclusive: cannot replace an existing file
            fsync_dir(chain)
            if fail == name: os._exit(91)
        os.rename(chain/'checkpoints', chain/'.retired-checkpoints')
        fsync_dir(chain)
        if fail == 'retire': os._exit(91)
        raise RuntimeError('unrecognized fault phase')


def recover(case, fail=None):
    chain = case/'chain-0'
    with (chain/'launch.lock').open('r+b') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        current, retired = chain/'checkpoints', chain/'.retired-checkpoints'
        if current.exists() == retired.exists():
            raise ValueError('ambiguous checkpoint state')
        original = (retired if retired.exists() else current)/'state.bin'
        if sha(original) != hashlib.sha256(b'dummy-original-checkpoint\n').hexdigest():
            raise ValueError('dummy checkpoint digest mismatch')
        if retired.exists():
            os.rename(retired, current)
            fsync_dir(chain)
        if fail == 'rename': os._exit(92)
        # Confined to this exclusively created dummy chain and known marker names.
        for name in MARKERS:
            marker = chain/name
            if marker.exists():
                expected = case/'archive'/name
                x, y = marker.stat(), expected.stat()
                if (x.st_dev, x.st_ino) != (y.st_dev, y.st_ino):
                    raise ValueError('dummy marker is not expected hardlink')
                marker.unlink()
                fsync_dir(chain)
                if fail == name: os._exit(92)
        fsync_dir(chain)
        if not (current/'state.bin').is_file() or any((chain/n).exists() for n in MARKERS):
            raise ValueError('dummy rollback not clean')


def main():
    ROOT.mkdir()  # exclusive; never touch an existing probe
    for phase in PHASES:
        case = ROOT/('case-'+phase.replace('.', '_'))
        case.mkdir(); chain = case/'chain-0'; chain.mkdir()
        checkpoint = chain/'checkpoints'; checkpoint.mkdir()
        (checkpoint/'state.bin').write_bytes(b'dummy-original-checkpoint\n')
        (chain/'launch.lock').write_bytes(b'')
        staged = case/'archive'; staged.mkdir()
        for name in MARKERS: (staged/name).write_text('dummy '+name+'\n')
        proc = subprocess.run([sys.executable, '-B', __file__, 'worker', str(case), phase], check=False)
        if proc.returncode != 91: raise RuntimeError('fault did not fire at '+phase)
        if phase != 'journal' and not any((chain/n).exists() for n in MARKERS):
            raise RuntimeError('marker absent after install')
        recover(case)
        print('PASS fault and recovery:', phase, flush=True)
    for phase in ('rename',)+MARKERS:
        case=ROOT/('case-recover-'+phase.replace('.', '_'))
        case.mkdir(); chain=case/'chain-0';chain.mkdir()
        checkpoint=chain/'checkpoints';checkpoint.mkdir()
        (checkpoint/'state.bin').write_bytes(b'dummy-original-checkpoint\n')
        (chain/'launch.lock').write_bytes(b'')
        staged=case/'archive';staged.mkdir()
        for name in MARKERS: (staged/name).write_text('dummy '+name+'\n')
        proc=subprocess.run([sys.executable,'-B',__file__,'worker',str(case),'retire'],check=False)
        if proc.returncode != 91: raise RuntimeError('switch fault did not fire')
        proc=subprocess.run([sys.executable,'-B',__file__,'recover-crash',str(case),phase],check=False)
        if proc.returncode != 92: raise RuntimeError('recovery fault did not fire at '+phase)
        recover(case)
        print('PASS recovery interrupted and retried:',phase,flush=True)
    print('PASS all dummy crash points; dummy cases retained:', ROOT)


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] in ('worker', 'recover-crash'):
        candidate = Path(sys.argv[2])
        if (candidate.parent != ROOT or not candidate.name.startswith('case-') or
                candidate.resolve(strict=True) != candidate or
                (candidate/'chain-0').resolve(strict=True) != candidate/'chain-0' or
                (candidate/'archive').resolve(strict=True) != candidate/'archive'):
            raise ValueError('refusing non-dummy case')
        if sys.argv[1] == 'worker': worker(candidate, sys.argv[3])
        else: recover(candidate, sys.argv[3])
    else:
        main()
