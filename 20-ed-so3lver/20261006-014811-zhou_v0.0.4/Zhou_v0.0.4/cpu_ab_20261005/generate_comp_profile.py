"""Clone the reviewed A/B test with only the isolated CompOperator identity changed."""
from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parent
out = root / 'comp_profile'
old_tree = 'e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1'
new_tree = '673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
old_comp = '192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da'
new_comp = '93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600'
old_seg = 'e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36'
new_seg = 'a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6'

def replace_one(s, before, after):
    assert s.count(before) == 1, before
    return s.replace(before, after)

def save(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(body.encode('utf-8'))

s = (root/'code/physical_ab.jl').read_text(encoding='utf-8')
s = replace_one(s, old_tree, new_tree)
s = replace_one(s, old_seg, new_seg)
s = replace_one(s, f'const COMP_SHA="{old_comp}"', f'const COMP_SHA="{old_comp}"\nconst COMP_CAND_SHA="{new_comp}"')
s = replace_one(s, '==COMP_SHA||error("CompOperator changed")', '==(variant=="baseline" ? COMP_SHA : COMP_CAND_SHA)||error("CompOperator identity differs")')
s = replace_one(s, '"comp_sha256"=>COMP_SHA', '"comp_sha256"=>(variant=="baseline" ? COMP_SHA : COMP_CAND_SHA)')
s = replace_one(s, 'candidate differs only pinned seg_operator source', 'candidate differs only pinned comp_operator source')
save(out/'code/physical_ab.jl', s)

s = (root/'code/compare_ab.py').read_text(encoding='utf-8')
s = replace_one(s, old_tree, new_tree)
needle = "require(self.identity['package_sha256']==(BASE if variant=='baseline' else CAND),'Wrong package fingerprint')"
s = replace_one(s, needle, needle + f"\n        require(self.identity['comp_sha256']==('{old_comp}' if variant=='baseline' else '{new_comp}'),'Wrong per-variant CompOperator fingerprint')")
s = replace_one(s, "'repair_sha256','comp_sha256','harness_sha256'", "'repair_sha256','harness_sha256'")
save(out/'code/compare_ab.py', s)

for file in (root/'deploy').iterdir():
    if not file.is_file(): continue
    s = file.read_text(encoding='utf-8')
    s = s.replace('/nfs/work/researcher/Zhou004_CPU_AB_20261005', '/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005')
    s = s.replace('example-node-384-1', 'example-node-384-4').replace('Zhou004_CPU_N8N10_AB', 'Zhou004_Alloc_N8N10_AB')
    s = s.replace('optimizer/audit_candidate.py', 'optimizer/audit_comp_candidate.py')
    save(out/'deploy'/file.name, s)
receipts = {}
for name in ('physical_ab.jl','compare_ab.py'):
    receipts[name] = {'baseline_harness_sha256':hashlib.sha256((root/'code'/name).read_bytes()).hexdigest(),
                      'comp_profile_sha256':hashlib.sha256((out/'code'/name).read_bytes()).hexdigest()}
save(out/'profile_identity.json',json.dumps(receipts,indent=2)+'\n')
print(json.dumps(receipts,indent=2))
