"""Simulate launch races with dummy chains across login FUSE and compute NFS.

All paths are fixed to a newly created, dedicated test directory. No real chain
is modified.  An initial marker check, flock and the actual prepare() check
are exercised through the frozen frontend.run.launch implementation.
"""
import fcntl
import json
import os
from pathlib import Path
import select
import socket
import subprocess
import sys

ROOT = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_staging/dual_lock_marker_probe_20261213_v1')
SCRIPT = '/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/archive_tools/probe_dual_lock_marker.py'
PYTHON = '/nfs/work/researcher/venv_dqcp_v2/bin/python'
RELEASE_SRC = '/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/release/src'


def emit(obj):
    print(json.dumps(obj, sort_keys=True), flush=True)


def remote(node, *args):
    return ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=10', node,
            PYTHON, '-B', SCRIPT, *map(str, args)]


def local(*args):
    return [PYTHON, '-B', SCRIPT, *map(str, args)]


def readline(proc, label):
    if not select.select([proc.stdout], [], [], 25)[0]:
        raise RuntimeError(label+' timed out before its handshake')
    line = proc.stdout.readline()
    if not line:
        raise RuntimeError(label+' exited: '+proc.stderr.read()[-1000:])
    return json.loads(line)


def finish(proc):
    if proc.poll() is None:
        try:
            proc.stdin.write('\n'); proc.stdin.flush()
        except (BrokenPipeError, ValueError):
            pass
    out, err = proc.communicate(timeout=25)
    if proc.returncode != 0:
        raise RuntimeError('child failed: '+str(proc.returncode)+' '+err[-1000:])
    return out, err


def hold(chain):
    with (chain/'launch.lock').open('r+b') as fd:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        st = os.fstat(fd.fileno())
        emit(dict(event='holding', host=socket.gethostname(), inode=st.st_ino, device=st.st_dev))
        sys.stdin.readline()


def launch_probe(chain):
    sys.path.insert(0, RELEASE_SRC)
    from frontend import run
    original = run.archive_markers
    def after_initial_check(folder):
        result = original(folder)
        emit(dict(event='initial-check', marker=result, host=socket.gethostname()))
        sys.stdin.readline()
        return result
    run.archive_markers = after_initial_check
    try:
        run.launch({}, chain, Path('/bin/true'), Path('/bin/true'))
    except Exception as exc:
        emit(dict(event='rejected', kind=type(exc).__name__, message=str(exc)))
    else:
        raise RuntimeError('unexpectedly launched')


def late_probe(chain):
    sys.path.insert(0, RELEASE_SRC)
    from frontend import run
    try:
        run.launch({}, chain, Path('/bin/true'), Path('/bin/true'))
    except Exception as exc:
        emit(dict(event='late-rejected', kind=type(exc).__name__, message=str(exc)))
    else:
        raise RuntimeError('unexpectedly launched')


def check_result(proc, expected_kind, expected_message=None):
    out, _ = finish(proc)
    rows = [json.loads(line) for line in out.splitlines() if line]
    if (len(rows) != 1 or rows[0]['event'] != 'rejected' or rows[0]['kind'] != expected_kind or
        expected_message is not None and expected_message not in rows[0]['message']):
        raise RuntimeError('unexpected launcher behavior '+repr(rows))
    return rows[0]


def run_case(name, where, hold_until_attempt):
    chain = ROOT/name/'chain-0'
    chain.mkdir(parents=True)
    (chain/'launch.lock').write_bytes(b'')
    (chain/'checkpoints').mkdir()
    (chain/'checkpoints'/'sentinel').write_text('original checkpoint untouched\n')
    launch_cmd = local('launch', chain) if where == 'login' else remote('epyc7j13-256-2', 'launch', chain)
    launcher = subprocess.Popen(launch_cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True)
    remote_holder = None
    try:
        initial = readline(launcher, 'launcher')
        if initial['event'] != 'initial-check' or initial['marker']:
            raise RuntimeError('initial check did not precede marker '+repr(initial))
        # FUSE and NFS locks are independent; hold both for the whole mutation.
        with (chain/'launch.lock').open('r+b') as login_lock:
            fcntl.flock(login_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            login_inode = os.fstat(login_lock.fileno()).st_ino
            remote_holder = subprocess.Popen(remote('epyc7j13-256-1', 'hold', chain),
                                             stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                             stderr=subprocess.PIPE, text=True)
            nfs_holder = readline(remote_holder, 'NFS holder')
            if nfs_holder['event'] != 'holding':
                raise RuntimeError('NFS holder failed')
            with (chain/'summary.json').open('x') as f:
                f.write('{"probe":true}\n'); f.flush(); os.fsync(f.fileno())
            if hold_until_attempt:
                result = check_result(launcher, 'BlockingIOError')
                launcher = None
            else:
                # Marker is installed; release both domains before continuing
                # the process that observed the old pre-lock state.
                finish(remote_holder); remote_holder = None
                fcntl.flock(login_lock, fcntl.LOCK_UN)
                result = check_result(launcher, 'ValueError', 'outside source and analysis archives')
                launcher = None
        if remote_holder is not None:
            finish(remote_holder); remote_holder = None
        # A fresh invocation after marker installation must stop at first check.
        cmd = local('late', chain) if where == 'login' else remote('epyc7j13-256-2', 'late', chain)
        late = subprocess.run(cmd, capture_output=True, text=True, timeout=25, check=True)
        late_result = json.loads(late.stdout)
        if late_result['kind'] != 'ValueError' or 'read-only' not in late_result['message']:
            raise RuntimeError('late marker check did not reject '+repr(late_result))
        if (chain/'input.bin').exists() or (chain/'logs').exists() or not (chain/'checkpoints'/'sentinel').is_file():
            raise RuntimeError('probe unexpectedly touched a computation')
        return dict(case=name, where=where, login_inode=login_inode, nfs_holder=nfs_holder,
                    first_check=initial, result=result, late=late_result)
    finally:
        if launcher is not None:
            finish(launcher)
        if remote_holder is not None:
            finish(remote_holder)


def main():
    ROOT.mkdir()  # exclusively named; never reuse or delete probe artifacts
    results = []
    for location in ('login', 'compute'):
        for hold_until in (True, False):
            name = location+('_held' if hold_until else '_released')
            results.append(run_case(name, location, hold_until))
    path = ROOT/'result.json'
    with path.open('x') as f:
        json.dump(dict(status='PASS', cases=results), f, indent=2, sort_keys=True)
        f.write('\n'); f.flush(); os.fsync(f.fileno())
    emit(dict(status='PASS', result=str(path), cases=results))


if __name__ == '__main__':
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1] == 'hold':
        hold(Path(sys.argv[2]))
    elif sys.argv[1] == 'launch':
        launch_probe(Path(sys.argv[2]))
    elif sys.argv[1] == 'late':
        late_probe(Path(sys.argv[2]))
    else:
        raise ValueError('invalid mode')
