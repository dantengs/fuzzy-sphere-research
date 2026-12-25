from pathlib import Path
import subprocess, hashlib, json
root=Path(__file__).resolve().parent
repo=Path('X:/research/fuzzy-sphere-physics-core-kimi')
current=Path('X:/research/fuzzy sphere计算优化/kimi-ds-gemini')
commit='c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c'
def git(repo,*args):
    return subprocess.check_output(['git','-c','safe.directory='+repo.as_posix(),'-C',str(repo),*args])
paths=git(repo,'ls-tree','-r','--name-only',commit,'models/SO5DQCP/src','packages/FuzzySphereCore/src','experiments').decode().splitlines()
records=[]
for name in paths:
    data=git(repo,'show',commit+':'+name)
    dest=root/'baseline'/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
    records.append(dict(version='baseline',path=name,sha256=hashlib.sha256(data).hexdigest(),lines=len(data.splitlines())))
for base in ['models/SO5DQCP/src','packages/FuzzySphereCore/src','experiments']:
    for src in sorted((current/base).glob('*.jl')):
        name=src.relative_to(current).as_posix();data=src.read_bytes()
        dest=root/'current'/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
        records.append(dict(version='current',path=name,sha256=hashlib.sha256(data).hexdigest(),lines=len(data.splitlines())))
(root/'provenance.json').write_text(json.dumps(dict(baseline_commit=commit,current_head=git(current,'rev-parse','HEAD').decode().strip(),current_status=git(current,'status','--short').decode(),files=records),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'files':len(records),'lines':sum(r['lines'] for r in records),'versions':{v:sum(r['version']==v for r in records) for v in ['baseline','current']}},ensure_ascii=False))
