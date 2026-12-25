"""Read-only Git/history/source verification; no physics computation or remote writes."""
from pathlib import Path
import subprocess, hashlib, json

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
DONOR = Path('X:/research/SO5 DQCP fuzzy sphere')
ALPHA = ROOT / 'alpha_v0.0.1'
PREFIX = 'optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/'

def git(repo, *args):
    return subprocess.check_output(['git', '-c', 'safe.directory='+repo.as_posix(), '-C', str(repo), *args])

rows = []
for revision in ['efb3b34', 'bd5bcc5', 'aa4c77d', 'e55410c']:
    rows.append({'repo':str(DONOR), 'revision':revision,
                 'commit':git(DONOR,'rev-parse',revision).decode().strip(),
                 'metadata':git(DONOR,'show','-s','--format=%H%n%T%n%P%n%aI%n%s',revision).decode().strip()})
for revision in ['86a32c1', 'bfa44b1', 'a912a7f', '7604fe4', 'c2c0c8c']:
    rows.append({'repo':str(ALPHA), 'revision':revision,
                 'commit':git(ALPHA,'rev-parse',revision).decode().strip(),
                 'metadata':git(ALPHA,'show','-s','--format=%H%n%T%n%P%n%aI%n%s',revision).decode().strip()})

files=[]
for name in ['FourTowerDQCP.jl','FourTowerCD8.jl']:
    path=PREFIX+name
    data=git(DONOR,'show','bd5bcc5:'+path)
    target=OUT/'source'/'first_four_tower'/name
    target.parent.mkdir(parents=True,exist_ok=True); target.write_bytes(data)
    versions={rev:hashlib.sha256(git(DONOR,'show',rev+':'+path)).hexdigest()
              for rev in ['bd5bcc5','aa4c77d','e55410c']}
    files.append({'path':path,'frozen_path':str(target),'sha256_by_commit':versions,
                  'current_worktree_sha256':hashlib.sha256((DONOR/path).read_bytes()).hexdigest()})

path = 'optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/FourTowerCompactRBMAdapter.jl'
target = OUT/'source'/'first_four_tower'/'FourTowerCompactRBMAdapter.jl'
target.write_bytes(git(DONOR,'show','bd5bcc5:'+path))
files.append({'path':path,'frozen_path':str(target),
              'sha256_by_commit':{rev:hashlib.sha256(git(DONOR,'show',rev+':'+path)).hexdigest()
                                  for rev in ['bd5bcc5','aa4c77d','e55410c']}})

for path in ['models/SO5DQCP/src/'+n+'.jl' for n in ['tower','channels','blocks','action','observables','tensors','transitions','SO5DQCP']]+['experiments/raw_helpers.jl','experiments/raw_pipeline.jl','experiments/raw_coordinates.jl','experiments/n8_pipeline.jl','packages/FuzzySphereCore/src/solvers.jl','packages/FuzzySphereCore/src/operators.jl']:
    data=git(ALPHA,'show','c2c0c8c:'+path)
    sha=hashlib.sha256(data).hexdigest()
    entry={'path':path,'git_sha256':sha,'working_tree_normalized_matches':(ALPHA/path).read_bytes().replace(b'\r\n',b'\n')==data.replace(b'\r\n',b'\n')}
    probe_source=ROOT/'docs'/'pre_kimi_c2c0c8c_reference'/path
    if probe_source.exists():
        entry['historical_probe_source_normalized_matches']=probe_source.read_bytes().replace(b'\r\n',b'\n')==data.replace(b'\r\n',b'\n')
    files.append(entry)

receipt=json.loads((ALPHA/'cluster_n8/source_receipt.json').read_text(encoding='utf-8-sig'))
receipt_matches=[]
for path,sha in receipt['files'].items():
    got=hashlib.sha256(git(ALPHA,'show','bfa44b1:'+path)).hexdigest()
    receipt_matches.append({'path':path,'receipt_sha256':sha,'bfa44b1_sha256':got,'matches':sha==got})

result={'scope':'Static source and archived evidence verification only; no ED, benchmark, Slurm, or remote action.',
        'commits':rows,'source_files':files,'bfa44b1_deployment_receipt_matches':receipt_matches,
        'alpha_worktree_status':git(ALPHA,'status','--porcelain').decode(),
        'first_four_tower_history':git(DONOR,'log','aa4c77d','--reverse','--format=%H %aI %s','--',PREFIX+'FourTowerDQCP.jl').decode(),
        'oracle_history':git(DONOR,'log','--all','--reverse','--format=%H %aI %s','--','optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_oracle').decode()}
(OUT/'provenance.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'source_files':len(files),'receipt_files':len(receipt_matches),'receipt_matches':sum(x['matches'] for x in receipt_matches),'source_mismatches':[x['path'] for x in files if x.get('working_tree_normalized_matches') is False],'probe_mismatches':[x['path'] for x in files if x.get('historical_probe_source_normalized_matches') is False]},ensure_ascii=False))
