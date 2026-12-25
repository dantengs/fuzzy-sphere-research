"""Cross-compute-node lock test on one completed chain; no content is changed."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import select
import socket
import subprocess
import sys

PATH = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/pilot_first/pilot_N8_g1p0_theta13p76_gaussian/chain-0/launch.lock')
REMOTE = '/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_tools/probe_nfs_lock_clients.py'
PYTHON = '/nfs/work/researcher/venv_dqcp_v2/bin/python'


def worker(mode, api):
    method = fcntl.flock if api == 'flock' else fcntl.lockf
    with PATH.open('r+b') as fd:
        st = os.fstat(fd.fileno())
        info = dict(host=socket.gethostname(), pid=os.getpid(), inode=st.st_ino, device=st.st_dev,
                    sha256=hashlib.sha256(fd.read()).hexdigest())
        try:
            method(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            info['result'] = 'blocked'
        else:
            info['result'] = 'locked'
        print(json.dumps(info), flush=True)
        if mode == 'hold':
            if info['result'] != 'locked':
                raise RuntimeError('cannot acquire holder lock')
            sys.stdin.readline()


def command(node, mode, api):
    return ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=10', node,
            PYTHON, '-B', REMOTE, mode, api]


def test(api):
    proc = subprocess.Popen(command('epyc7j13-256-1', 'hold', api), stdin=subprocess.PIPE,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try:
        if not select.select([proc.stdout], [], [], 20)[0]:
            raise RuntimeError('holder did not respond within 20s')
        holder = json.loads(proc.stdout.readline())
        challenger_proc = subprocess.run(command('epyc7j13-256-2', 'try', api),
                                         capture_output=True, text=True, timeout=20, check=True)
        challenger = json.loads(challenger_proc.stdout)
        if (holder['result'] != 'locked' or challenger['result'] != 'blocked' or
            holder['host'] == challenger['host'] or holder['inode'] != challenger['inode'] or
            holder['sha256'] != challenger['sha256']):
            raise RuntimeError('lock/file mismatch '+repr((holder, challenger)))
        print(json.dumps(dict(api=api, holder=holder, challenger=challenger)), flush=True)
    finally:
        if proc.poll() is None:
            proc.stdin.write('\n'); proc.stdin.flush()
        proc.communicate(timeout=10)


if __name__ == '__main__':
    if len(sys.argv) == 3:
        worker(sys.argv[1], sys.argv[2])
    else:
        test('flock')
        test('lockf')
