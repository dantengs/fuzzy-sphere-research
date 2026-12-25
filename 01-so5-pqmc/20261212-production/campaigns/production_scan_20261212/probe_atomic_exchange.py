"""Exercise exchange and interrupted recovery in an isolated NFS directory."""
import ctypes
import json
import os
from pathlib import Path
import sys

root = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_staging/exchange_probe_20261213_v1')
source, staged = root/'chain-0', root/'staged'


def exchange(a, b):
    libc = ctypes.CDLL(None, use_errno=True)
    operation = getattr(libc, 'renameat2', None)
    if operation is None:
        raise RuntimeError('libc renameat2 unavailable')
    if operation(-100, os.fsencode(a), -100, os.fsencode(b), 2):
        code = ctypes.get_errno()
        raise OSError(code, os.strerror(code))


def syncdir(p):
    fd = os.open(p, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


if sys.argv[1] == 'prepare-crash':
    root.mkdir()  # exclusive, never reuse or clean an existing probe
    source.mkdir(); staged.mkdir()
    (source/'original-checkpoint').write_text('original\n')
    (source/'launch.lock').write_text('')
    (staged/'COMPLETE').write_text('archive\n')
    os.link(source/'launch.lock', staged/'launch.lock')
    journal = root/'journal.json'
    with journal.open('x') as out:
        json.dump(dict(expect_original='chain-0', expect_archive='staged'), out)
        out.flush(); os.fsync(out.fileno())
    syncdir(source); syncdir(staged); syncdir(root)
    exchange(source, staged)
    syncdir(root)
    # Simulate crash after the atomic exchange, before a success record exists.
    os._exit(77)
elif sys.argv[1] == 'recover':
    if not (source/'COMPLETE').is_file() or not (staged/'original-checkpoint').is_file():
        raise RuntimeError('unexpected post-interruption state')
    a, b = (source/'launch.lock').stat(), (staged/'launch.lock').stat()
    if (a.st_dev, a.st_ino) != (b.st_dev, b.st_ino):
        raise RuntimeError('lock inode changed')
    exchange(source, staged)
    syncdir(root)
    if not (source/'original-checkpoint').is_file() or not (staged/'COMPLETE').is_file():
        raise RuntimeError('recovery failed')
    with (root/'recovery.json').open('x') as out:
        json.dump(dict(status='PASS', interrupted_after_exchange=True,
                       recovered_original='chain-0', shared_lock_inode=a.st_ino), out)
        out.flush(); os.fsync(out.fileno())
    syncdir(root)
    print('PASS exchange and recovery; dummy files retained:', root)
else:
    raise ValueError('expected prepare-crash or recover')
