"""Read-only live production provenance snapshot, stdlib Python 3.9 compatible."""
import datetime,hashlib,json,pathlib
B=pathlib.Path('/nfs/work/researcher/Tcc_v0.0.1_20261011');R=pathlib.Path('/nfs/work/researcher/Tcc_XY_Missing_20261017')
code=B/'code_v027/v027/Tcc_v0.0.1';files={};texts={}
def add(p,text=False):
    p=pathlib.Path(p)
    if p.is_file():
        d=p.read_bytes();files[str(p)]={'sha256':hashlib.sha256(d).hexdigest(),'bytes':len(d),'mtime':p.stat().st_mtime}
        if text:texts[str(p)]=d.decode('utf-8')
for folder in ('src','kk'):
    for p in (code/folder).rglob('*.jl'):add(p)
add(B/'code_v027/COMMIT',True);add(code/'src/version.jl',True)
for n in range(5,12):
    run=B/('results/supp_v027_20261016/N%d'%n if n<=10 else 'results/supp_v0116_20261012/N11')
    for name in ('spectrum.tsv','kk_projected_states.csv','kk_channel_coverage.csv','coverage_run.toml','manifest.toml'):
        add(run/name,name=='manifest.toml')
    for name in ('projected_states.csv','channel_coverage.csv'):add(run/'kk'/name)
    parity=B/('results/parity_20261016/N%d'%n if n<=9 else 'results/parity_20261016/N10_L4' if n==10 else 'results/parity_20261013/N11')
    for name in ('parity.csv','parity_kk.csv','parity_summary.toml'):add(parity/name,name.endswith('.toml'))
    ope=B/('results/ope3_20261016/N%d'%n if n<=9 else 'results/ope3_20261016/N10_L4' if n==10 else 'results/ope3_20261012/N11')
    add(ope/'ope3.toml',True)
    for sub in ('fullQ/N%d'%n,'stageB/half/N%d'%n):
        for name in ('xy_blocks_raw.csv','validation.json','run_manifest.toml','stageB_manifest.toml','input_binding.toml','projected_catalog.csv'):
            add(R/sub/name,name.endswith('.toml') or name=='validation.json')
result={'time_Asia_Shanghai':datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),'code_root':str(code),'files':files,'texts':texts,
        'deployed_code_snapshots':sorted(p.name for p in B.glob('code_v*') if p.is_dir()),
        'Tcc_project_roots':sorted(str(p) for p in B.parent.glob('Tcc*') if p.is_dir())}
p=R/'live_provenance_20261019.json';p.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'time':result['time_Asia_Shanghai'],'files':len(files),'path':str(p),'roots':result['Tcc_project_roots']}))
