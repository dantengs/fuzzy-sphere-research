"""Preserve explicit Slurm terminal observations promptly; never run or cancel jobs."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import time
from capture_lock import encoded, exclusive, regular_path, scheduler, sha, sync_dir, TERMINAL


def identity(raw,job,run,role):
    text=raw.decode('utf8','strict')
    def field(name):
        values=re.findall(r'(?:^|\s)'+re.escape(name)+r'=([^\s]+)',text)
        if len(values)!=1:raise ValueError('ambiguous or missing scheduler field')
        return values[0]
    expected={'JobId':job,'Command':str(run/'scripts'/(role+'.sbatch')),
              'StdOut':str(run/'private'/role/(job+'.stdout')),
              'StdErr':str(run/'private'/role/(job+'.stderr'))}
    if any(field(k)!=v for k,v in expected.items()):raise ValueError('scheduler identity')
    return field('JobState')


def watch(run,role,job,output,poll_seconds,query=None,sleep=time.sleep):
    if os.name!='posix':raise RuntimeError('Linux observer required')
    if role not in ('mc','ed') or not job.isdecimal() or poll_seconds<=0:raise ValueError('explicit role/job/poll interval required')
    os.umask(0o077)
    run=regular_path(run);output=regular_path(output,required=False)
    if run==output or run in output.parents or output in run.parents:raise ValueError('observer separate from run')
    output.mkdir(mode=0o700);sync_dir(output.parent)
    exclusive(output/'INCOMPLETE.json',encoded(dict(run=str(run),role=role,job=job,poll_seconds=poll_seconds)))
    if query is None:
        def query():return subprocess.run(['scontrol','--oneliner','show','job',job],capture_output=True,timeout=30)
    index=0
    try:
        while True:
            prefix=f'{index:08d}'
            try:result=query()
            except subprocess.TimeoutExpired as exc:
                exclusive(output/(prefix+'.stdout'),exc.stdout or b'')
                exclusive(output/(prefix+'.stderr'),exc.stderr or b'')
                exclusive(output/(prefix+'.json'),encoded(dict(returncode=None,observed_unix=time.time(),
                          timed_out=True,timeout_seconds=exc.timeout,stage='scheduler-query')))
                raise
            exclusive(output/(prefix+'.stdout'),result.stdout)
            exclusive(output/(prefix+'.stderr'),result.stderr)
            exclusive(output/(prefix+'.json'),encoded(dict(returncode=result.returncode,observed_unix=time.time())))
            if result.returncode:raise RuntimeError('scheduler record unavailable; no inferred terminal state')
            state=identity(result.stdout,job,run,role)
            if state in TERMINAL:
                raw,facts=scheduler(job,run,role,lambda unused:result.stdout)
                record=output/'terminal-scheduler.txt';exclusive(record,raw)
                registration=dict(schema='terminal-observation/1',run=str(run),role=role,job=job,
                                  scheduler=facts,record_path=str(record),record_sha256=sha(raw),
                                  observed_unix=time.time(),origin='direct scontrol terminal observation',
                                  independent_registration_required=True)
                exclusive(output/'TERMINAL.json',encoded(registration))
                return registration
            index+=1;sleep(poll_seconds)
    except BaseException as exc:
        exclusive(output/'FAILED.json',encoded(dict(error_type=type(exc).__name__,observation=index,
                  scope='metadata observation failed; completion not inferred')))
        raise


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path,required=True);p.add_argument('--role',choices=('mc','ed'),required=True)
    p.add_argument('--job',required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--poll-seconds',type=float,required=True)
    a=p.parse_args();record=watch(a.run,a.role,a.job,a.output,a.poll_seconds)
    print(json.dumps({k:record[k] for k in ('role','job','record_path','record_sha256')},sort_keys=True))


if __name__=='__main__':main()
