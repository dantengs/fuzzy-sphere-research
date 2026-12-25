from pathlib import Path
import subprocess,json,shlex
root=Path(__file__).resolve().parent.parent/'alpha_0.2.0/results'
for name in ('batch1_r2','batch2_r2','batch3','batch4'):
    remote='/nfs/work/researcher/alpha_0.1.0_memory/alpha_0.2.0_'+name+'/results'
    code="import pathlib,json;r=pathlib.Path("+repr(remote)+");print(json.dumps({str(p.relative_to(r)):p.read_text() for p in r.rglob('*') if p.is_file() and (p.suffix=='.toml' or p.name in ('resources.json','COMPLETE'))}))"
    data=json.loads(subprocess.check_output(['ssh','-o','BatchMode=yes','cluster-example','python3 -c '+shlex.quote(code)],text=True))
    for rel,text in data.items():
        dest=root/('parallel_'+name+'_cluster')/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_text(text,encoding='utf-8')
    print(name,len(data),'complete', 'COMPLETE' in data,flush=True)
