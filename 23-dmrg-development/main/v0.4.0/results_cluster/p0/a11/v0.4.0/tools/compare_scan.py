"""Audit a cold N=8 or N=10 comparison using public data, only after verification."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tests'))
from baseline import compare


def audit(path,archive):
    new = json.loads(path.read_bytes())
    N = new['N']
    threads = {8:8,10:16}[N]
    old = json.loads((archive/f'report-{N}.json').read_bytes())
    v = new['verification']
    folder = path.parent
    n = new['sweeps']
    assert new['seed']==1200702+10000*N and new['threads']==threads
    assert new['threshold']==1.e-9 and new['penalty']==8.
    assert len(new['jobs'])==len(new['scan_s'])==len(new['init_s'])==n>=2
    assert new['source']==sha256((folder.parent/'inputs.sha256').read_bytes()).hexdigest()
    assert len(new['checks'])==len(new['reconstruction'])==2
    assert max(new['reconstruction'])<1.e-8
    assert all('norm' in r and 'gram_error' in r for r in new['checks'])
    assert isclose(new['dmrg_s'],sum(new['scan_s'])+sum(new['init_s']))
    trace = []
    jobs = list(dict.fromkeys(new['jobs']))
    for i,j in enumerate(jobs):
        lines = (folder.parent/f'job-{j}.out').read_text().splitlines()
        mode = 'resume' if i else 'start'
        assert re.match(fr'{j} epyc9755-\S+ {threads} -m spin_dmrg.run {mode} {N} {folder.name} ',lines[0])
        assert new['source'] in lines[1] and lines[1].endswith(f'history {len(trace)}')
        scans = [line.split() for line in lines if line.startswith('checkpoint ')]
        for row in scans[:new['jobs'].count(j)]:
            assert new['jobs'][len(trace)]==j
            assert isclose(float(row[3]),new['scan_s'][len(trace)])
            trace.append(dict(job=j,peak_kib=int(row[5]),write_s=float(row[7]),wall_s=float(row[9])))
    assert len(trace)==n
    raw = (folder.parent/f'job-{v["job"]}.out').read_text().splitlines()
    assert json.loads(raw[-1])==new and f' {threads} -m spin_dmrg.run verify {N} {folder.name}' in raw[0]
    assert v['streamed']
    new['peak_kib'] = max(new['peak_kib'],max(t['peak_kib'] for t in trace))
    result = compare(new,archive)
    assert result['baseline_sha256']==old['sha256']
    result['new_run_jobs'] = jobs
    result['verification_job'] = v['job']
    result['write_s'] = sum(t['write_s'] for t in trace)
    result['new_wall_to_checkpoint_s'] = sum(max(t['wall_s'] for t in trace if t['job']==j) for j in jobs)
    result['new_last_two_s'] = new['scan_s'][-2:]
    result['old_last_two_s'] = old['stages'][-1]['sweep_body_s']
    result['old_verify'] = old['verification']
    result['new_verify'] = v
    result['verification_peak_no_growth'] = (v['peak_kib']<=old['verification']['peak_kib']
                                             if old.get('verification') else None)
    result['peak_ratio_new_over_old'] = new['peak_kib']/old['peak_kib']
    result['last_round_trip_ratio'] = None
    if result['historical_noninferior'] and result['same_threads'] and n%2==0:
        result['last_round_trip_ratio'] = sum(result['old_last_two_s'])/sum(result['new_last_two_s'])
    return result


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("result", type=Path)
    p.add_argument("--archive", type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(audit(a.result,a.archive),indent=2,allow_nan=False))
