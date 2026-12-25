"""Compare live production bytes with the Tcc Git ref and delivered inputs."""
from pathlib import Path
import hashlib,json,subprocess,tomllib
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
PKG=REPO/'analysis/Nle10_stable_release_20261019'
live=json.loads((HERE/'live_provenance_20261019.json').read_text(encoding='utf-8'))
B='/nfs/work/researcher/Tcc_v0.0.1_20261011';R='/nfs/work/researcher/Tcc_XY_Missing_20261017'
def git(*args):return subprocess.check_output(['git','-C',str(REPO),*args])
ref='Tcc_v0.0.1';commit=git('rev-parse',ref).decode().strip()
assert commit==live['texts'][B+'/code_v027/COMMIT'].strip()
code=[]
names=git('ls-tree','-r','--name-only',ref,'Tcc_v0.0.1/src','Tcc_v0.0.1/kk').decode().splitlines()
for name in names:
    if not name.endswith('.jl'):continue
    remote=B+'/code_v027/v027/'+name
    digest=hashlib.sha256(git('show',ref+':'+name)).hexdigest()
    actual=live['files'].get(remote,{}).get('sha256')
    code.append(dict(path=name,git_blob_sha256=digest,production_sha256=actual,match=digest==actual))
assert all(r['match'] for r in code),code
sources=[];stages=[]
for n in range(5,11):
    run=B+f'/results/supp_v027_20261016/N{n}'
    parity=B+(f'/results/parity_20261016/N{n}' if n<=9 else '/results/parity_20261016/N10_L4')
    ope=B+(f'/results/ope3_20261016/N{n}' if n<=9 else '/results/ope3_20261016/N10_L4')
    pairs=[(f'physics/N{n}/{name}',run+'/'+name) for name in ['spectrum.tsv','coverage_run.toml','manifest.toml']]
    pairs += [(f'physics/N{n}/kk_projected_states.csv',run+'/kk/projected_states.csv'),(f'physics/N{n}/kk_channel_coverage.csv',run+'/kk/channel_coverage.csv')]
    pairs += [(f'physics/N{n}/{name}',parity+'/'+name) for name in ['parity.csv','parity_kk.csv']]
    pairs += [(f'physics/N{n}/ope3.toml',ope+'/ope3.toml')]
    pairs += [(f'fullQ/N{n}/{name}',R+f'/fullQ/N{n}/'+name) for name in ['xy_blocks_raw.csv','validation.json','run_manifest.toml']]
    pairs += [(f'half/N{n}/{name}',R+f'/stageB/half/N{n}/'+name) for name in ['xy_blocks_raw.csv','projected_catalog.csv','validation.json','stageB_manifest.toml','input_binding.toml']]
    for local,remote in pairs:
        lp=PKG/'inputs'/local
        if not lp.exists():continue
        a=hashlib.sha256(lp.read_bytes()).hexdigest();b=live['files'].get(remote,{}).get('sha256')
        sources.append(dict(N=n,local=local,remote=remote,package_sha256=a,live_sha256=b,match=a==b))
    m=tomllib.loads(live['texts'][run+'/manifest.toml'])
    for stage in ('basis','spectrum','targets','kk','summary'):
        p=m['stages'][stage]
        stages.append(dict(N=n,stage=stage,status=p.get('status'),producer_version=p.get('producer_version'),producer_commit=p.get('producer_commit')))
        assert p.get('status')=='done' and p.get('producer_version')=='0.2.7' and p.get('producer_commit')==commit
assert all(r['match'] for r in sources),[r for r in sources if not r['match']]
result=dict(status='ALL_PASS',checked_at=live['time_Asia_Shanghai'],reference_branch=ref,reference_commit=commit,
    checked_source_files=len(code),checked_result_files=len(sources),checked_production_stages=len(stages),
    production_code_matches_git=True,delivered_inputs_match_live_results=True,all_stages_Tcc_v027=True,
    source_files=code,result_files=sources,stages=stages,
    interpretation='Latest known deployed production v0.2.7 and Tcc_v0.0.1 ref verified; unrelated working-tree HEAD is not used as the Tcc version.')
(HERE/'provenance_verification.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ['source_files','result_files','stages']},ensure_ascii=False,indent=2))
