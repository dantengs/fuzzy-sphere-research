"""Enumerate registered chain IDs against one expanded queue. No writes to runs."""
from pathlib import Path
from hashlib import sha256
from collections import Counter
from datetime import datetime, timezone, timedelta
import subprocess, json, re, sys
P = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')
T = Path('/nfs/work/researcher/dqcp_thermal3200_20261212.on2_qi48')
pins = {P:'6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280',
        T:'3b95e4315409bc5dbbe3285459b66ec179e4aba306f048cff2d1c18cd05a977d'}
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def load(p):
    return json.loads(p.read_bytes())
def inventory():
    reg = {}
    jobs = set()
    for base, folders in [(P, [P/'pilot_first']+sorted((P/'pilot_remaining').glob('batch_??'))), (T,[T/'production'])]:
        release=base/'release'
        assert digest(release/'freeze.sha256')==pins[base]
        subprocess.run(['sha256sum','--quiet','-c','freeze.sha256'],cwd=release,check=True)
        pre=load(base/'preflight.json')
        ncfg=0
        for folder in folders:
            camp=load(folder/'campaign.json')
            assert camp['release_sha256']==pins[base]
            assert camp['binary_sha256']==digest(release/'build/dqcp_cpu')
            assert camp['blas_sha256']=='06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b'
            assert set(x.name for x in folder.glob('*/audit') for x in [x.parent])==set(camp['points'])
            for name,entry in camp['points'].items():
                ncfg+=1
                assert pre['points'][name]==entry and entry['chains']==list(range(16))
                cfg=entry['cfg']
                frozen=release/'src'/'configs'/entry['config']
                assert frozen.stem==name and load(frozen)==cfg and digest(frozen)==entry['config_sha256']
                (rcpt,)=(folder/name/'audit').glob('*.json')
                rec=load(rcpt)
                assert rec['job'] not in jobs and rec['exit_code']==0 and rec['chain_ids']==entry['chains']
                assert rec['release_sha256']==pins[base] and rec['config_sha256']==entry['config_sha256']
                jobs.add(rec['job'])
                assert name not in reg
                reg[name]=dict(folder=str(folder),base=str(base),cfg=cfg,config_sha256=entry['config_sha256'],
                    campaign_sha256=digest(folder/'campaign.json'),receipt_sha256=digest(rcpt),job=rec['job'],states={})
        assert ncfg==len(pre['points'])==(320 if base==P else 4)
    grid={(v['cfg']['n'],v['cfg']['g'],v['cfg']['dt'],v['cfg']['slices'],v['cfg']['init_mode'])
           for v in reg.values() if v['base']==str(P)}
    assert grid=={(n,g,d,l,m) for n in (8,12,16,20,24) for g in (.5,.7,.9,1.,1.1,1.2,1.5,3.)
                  for d,l in ((.04,344),(.04,460),(.04,576),(.02,920)) for m in ('gaussian','zeros')}
    q=subprocess.check_output(['squeue','-r','-h','-u','researcher','-o','%F %K %T'],text=True)
    stamp=datetime.now(timezone(timedelta(hours=8))).isoformat()
    pending={}
    for line in q.splitlines():
        job,cid,status=line.split()
        if job in jobs:
            assert (job,cid) not in pending
            pending[job,cid]=status
    for name,v in reg.items():
        point=Path(v['folder'])/name
        assert {c.name for c in point.glob('chain-*')} <= {'chain-'+str(i) for i in range(16)}
        for i in range(16):
            status=pending.pop((v['job'],str(i)),None)
            if not status:
                logs=list((point/('chain-'+str(i))/'logs').glob('*.json'))
                status='NOT_IN_QUEUE_OR_COMPLETE'
                if len(logs)==1:
                    rec=load(logs[0])
                    if rec['status']=='COMPLETE' and rec['exit_code']==0:
                        audit=point/'audit'/(rec['slurm']['JOB_ID']+'.log')
                        if audit.exists() and re.findall(r'(?m)^exit=(\d+)',audit.read_text())==['0']:
                            status='COMPLETE'
            v['states'][i]=status
    assert not pending
    return dict(stamp=stamp,groups=reg)
if __name__=='__main__':
    snapshot=inventory()
    with open(sys.argv[1],'x') as f:
        json.dump(snapshot,f,sort_keys=True)
    print(snapshot['stamp'],Counter((v['cfg']['warmup'],v['cfg']['n'],st) for v in snapshot['groups'].values() for st in v['states'].values()))
