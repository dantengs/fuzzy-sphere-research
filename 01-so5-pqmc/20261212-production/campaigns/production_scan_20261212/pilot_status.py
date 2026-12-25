"""Read-only progress overview; the full analyzer performs authoritative checks."""
import json,re,sys
from pathlib import Path
root=Path(sys.argv[1]); spec=json.loads((root/'campaign.json').read_text())
for name,p in sorted(spec['points'].items()):
    c=p['cfg']; expected=c['warmup']+3*c['block_length']*c['measure_every']; ok=0; stages={}
    for i in p['chains']:
        path=root/name/f'chain-{i}'
        try:
            gen=(path/'checkpoints/latest').read_text().strip()
            m=json.loads((path/'checkpoints'/gen/'manifest.json').read_text())
            if m['sweep']!=expected:raise ValueError('partial')
            log=json.loads((path/'logs'/(m['attempt']+'.json')).read_text())
            audit=(root/name/'audit'/(log['slurm']['JOB_ID']+'.log')).read_text()
            if log['status']!='COMPLETE' or log['exit_code']!=0 or re.findall(r'(?m)^exit=([0-9]+)(?:\s|$)',audit)!=['0']:
                raise ValueError('exit_unverified')
            ok+=1
        except (OSError,KeyError,ValueError,json.JSONDecodeError) as e:
            key=str(e) if isinstance(e,ValueError) else type(e).__name__
            stages[key]=stages.get(key,0)+1
    print(name, f'{ok}/{len(p["chains"])}',stages,flush=True)
