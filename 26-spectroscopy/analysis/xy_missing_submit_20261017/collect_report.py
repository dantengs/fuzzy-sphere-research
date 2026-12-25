"""Snapshot small result tables and logs; never loads eigenvectors or submits jobs."""
import datetime,hashlib,json,pathlib,tarfile
r=pathlib.Path('/nfs/work/researcher/Tcc_XY_Missing_20261017')
files=[]
for sub in ('fullQ','stageB','logs'):
    files += [p for p in (r/sub).rglob('*') if p.is_file() and p.suffix in ('.csv','.json','.toml','.out') and not any(x.endswith('.ckpt') for x in p.parts)]
files += [p for p in r.glob('*receipt.json') if p.is_file()]
now=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()
summary={'time_Asia_Shanghai':now,'validations':{},'log_tails':{},'files':{}}
for p in sorted(set(files)):
    name=str(p.relative_to(r));data=p.read_bytes()
    summary['files'][name]={'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
    if p.name=='validation.json':summary['validations'][str(p.parent.relative_to(r))]=json.loads(data)
    if p.suffix=='.out':summary['log_tails'][name]='\n'.join(data.decode('utf-8',errors='replace').splitlines()[-22:])
p=r/'manual_report_snapshot.json';p.write_text(json.dumps(summary,indent=2)+'\n');files.append(p)
archive=r/'manual_report_20261017.tar.gz'
with tarfile.open(archive,'w:gz') as t:
    for p in sorted(set(files)):t.add(p,arcname=str(p.relative_to(r)),recursive=False)
print(json.dumps({'time':now,'archive':str(archive),'bytes':archive.stat().st_size,'validations':summary['validations'],'log_tails':summary['log_tails']},indent=2))
