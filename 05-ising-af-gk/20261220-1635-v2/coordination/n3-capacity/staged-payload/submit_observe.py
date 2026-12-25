"""Exactly one explicit capacity submission and read-only scheduler observation."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from datetime import datetime, timezone

BASE = Path(__file__).resolve().parent
TERMINAL = {'COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY',
            'PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}


def now():
    return datetime.now(timezone.utc).isoformat()


def raw(path, data):
    with path.open('xb') as stream:
        stream.write(data); stream.flush(); os.fsync(stream.fileno())


def save(path, value):
    raw(path, (json.dumps(value, indent=2, allow_nan=False)+'\n').encode())


def command(argv, prefix):
    started = now()
    try:
        result = subprocess.run(argv, capture_output=True, timeout=30)
    except subprocess.TimeoutExpired as exc:
        raw(prefix.with_suffix('.stdout'), exc.stdout or b'')
        raw(prefix.with_suffix('.stderr'), exc.stderr or b'')
        save(prefix.with_suffix('.json'), dict(started_utc=started, finished_utc=now(),
              timed_out=True, timeout=exc.timeout, argv=argv))
        raise
    raw(prefix.with_suffix('.stdout'), result.stdout)
    raw(prefix.with_suffix('.stderr'), result.stderr)
    save(prefix.with_suffix('.json'), dict(started_utc=started, finished_utc=now(),
          returncode=result.returncode, argv=argv))
    return result


def main():
    os.umask(0o077)
    if len(sys.argv) != 2:
        raise ValueError('explicit frozen inventory digest required')
    expected = sys.argv[1]
    actual = hashlib.sha256((BASE/'SHA256SUMS').read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError('external inventory digest mismatch')
    save(BASE/'private/SUBMISSION_STARTED.json', dict(started_utc=now(), inventory_sha256=expected,
         constraint='epyc9755', node='example-node-384-0', cpus=1, memory='8G', walltime='00:03:00'))
    try:
        probe = command(['scontrol','--oneliner','show','node','example-node-384-0'],BASE/'private/node-before-submit')
        if probe.returncode:
            raise RuntimeError('node metadata query failed before submission')
        result = command(['/usr/bin/sbatch','--parsable','--no-requeue',
                 '--export=CAPACITY_INVENTORY_SHA256='+expected,str(BASE/'capacity.sbatch')],BASE/'private/submission')
        match = re.fullmatch(rb'([0-9]+)(?:;[A-Za-z0-9_.-]+)?\s*', result.stdout)
        if result.returncode or not match:
            raise RuntimeError('submission failed or identity ambiguous; no retry')
        job = match.group(1).decode()
        save(BASE/'private/SUBMISSION.json', dict(job=job, registered_utc=now(), inventory_sha256=expected))
        print(json.dumps(dict(process='submitted',job=job)),flush=True)
        observations = BASE/'private/observations'; observations.mkdir(mode=0o700)
        index = 0; previous = None
        while True:
            current = command(['scontrol','--oneliner','show','job',job],observations/str(index).zfill(6))
            if current.returncode:
                raise RuntimeError('scheduler record unavailable; completion is not inferred')
            text = current.stdout.decode('utf-8','strict')
            def field(name):
                values = re.findall(r'(?:^|\s)'+re.escape(name)+r'=([^\s]+)',text)
                if len(values) != 1: raise ValueError('missing or ambiguous scheduler identity')
                return values[0]
            if (field('JobId') != job or field('Command') != str(BASE/'capacity.sbatch')
                    or field('StdOut') != str(BASE/'private'/(job+'.stdout'))
                    or field('StdErr') != str(BASE/'private'/(job+'.stderr'))):
                raise ValueError('scheduler job identity mismatch')
            state = field('JobState')
            if state != previous:
                print(json.dumps(dict(process='observed',job=job,state=state)),flush=True)
                previous = state
            if state in TERMINAL:
                raw(BASE/'private/terminal-scheduler.txt',current.stdout)
                save(BASE/'private/TERMINAL.json',dict(job=job,state=state,observed_utc=now(),
                     scheduler_sha256=hashlib.sha256(current.stdout).hexdigest()))
                command(['sacct','--jobs',job,'--parsable2','--noheader',
                         '--format=JobIDRaw,State,ExitCode,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS,NodeList,Submit,Start,End'],
                         BASE/'private/accounting')
                print(json.dumps(dict(process='terminal-preserved',job=job,state=state)),flush=True)
                return
            index += 1
            time.sleep(2)
    except BaseException as exc:
        save(BASE/'private/OBSERVER_FAILED.json',dict(error_type=type(exc).__name__,failed_utc=now(),
             scope='submission or metadata observation failed; no automatic retry'))
        raise


if __name__ == '__main__':
    main()
