"""Check the existing completed chain lock across NFS clients, without writes."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys

path = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/pilot_first/pilot_N8_g1p0_theta13p76_gaussian/chain-0/launch.lock')
before = hashlib.sha256(path.read_bytes()).hexdigest()
child = ("import fcntl,sys,os,socket,json,hashlib; f=open(sys.argv[1],'r+b'); "
         "s=os.fstat(f.fileno()); "
         "print(json.dumps(dict(host=socket.gethostname(),pid=os.getpid(),inode=s.st_ino,"
         "device=s.st_dev,sha256=hashlib.sha256(f.read()).hexdigest())),flush=True); "
         "fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)")
with path.open('r+b') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    parent = os.fstat(lock.fileno())
    # A successful child means the lock did not exclude a different client.
    result = subprocess.run(['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=10',
                             'epyc7j13-256-2', 'python3', '-c', repr(child), str(path)],
                            capture_output=True, text=True, timeout=20)
    if result.returncode == 0 or 'BlockingIOError' not in result.stderr:
        raise RuntimeError('cross-node lock exclusion not established: code='+str(result.returncode)
                           +' stdout='+repr(result.stdout[-500:])+' stderr='+repr(result.stderr[-500:]))
    other = json.loads(result.stdout)
    if other['host'] == socket.gethostname() or other['inode'] != parent.st_ino or other['sha256'] != before:
        raise RuntimeError('different host or file identity not established: '+repr(other))
if hashlib.sha256(path.read_bytes()).hexdigest() != before:
    raise RuntimeError('lock content unexpectedly changed')
print('PASS:', socket.gethostname(), 'pid', os.getpid(), 'inode', parent.st_ino,
      'excluded second NFS client', other, '; lock bytes unchanged')
