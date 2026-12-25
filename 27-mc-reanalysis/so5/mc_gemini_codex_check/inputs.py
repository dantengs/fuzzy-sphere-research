"""Collect the same isolated inputs as in the previous two conversations."""
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parent
base=root.parent
source=base/'mc_panel_independent'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def cp(path,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    if not target.exists():target.write_bytes(path.read_bytes())
    assert sha(path)==sha(target)
for i in 'AB':
    old=source/i
    here=root/i
    for n in ['refit/fit_v2.py','refit/solver_status.json','refit/'+i+'_refit.txt','fig2.pdf','figs1.pdf']+(['A3.txt','A4.txt','extract_v2.py'] if i=='A' else ['B2.txt','extract.py']):
        cp(old/n,here/n)
    fm=json.loads((root/'receipts'/f'{i}_forward.json').read_text(encoding='utf8'))
    for n,h in fm['files'].items():
        cp(old/'codex_submission'/n,here/'codex_submission'/n)
        assert sha(here/'codex_submission'/n)==h
    prev=json.loads((base/'mc_gemini_refit'/'receipts'/f'{i}2_request.json').read_text(encoding='utf8'))['j']
    (root/'receipts'/f'{i}_prior.json').write_text(json.dumps(prev,indent=2,ensure_ascii=False),encoding='utf8')
    print(i,len(fm['files']),sha(here/'refit/fit_v2.py'))
audit=base/'mc_codex_replication'/'audit'
for n in ['rescore.py','new_check.py','ordered_differences.csv','reference/matched_data.csv','reference/model_results.csv','reference/hashes.json','reference/A/solver_status.json','reference/B/solver_status.json','reference/A/A_refit.txt','reference/B/B_refit.txt']:
    cp(audit/n,root/'audit'/n)

