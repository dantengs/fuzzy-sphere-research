"""Strict one-file CompOperator candidate gate; no package or checkpoint mutations."""
import hashlib,json,sys
from pathlib import Path
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tree(root):
    hashes={p.relative_to(root).as_posix():sha(p) for p in root.rglob('*.jl')}
    return hashes,hashlib.sha256('\n'.join(f'{n}:{hashes[n]}' for n in sorted(hashes)).encode()).hexdigest()
a,b=map(Path,sys.argv[1:]);A,ah=tree(a/'src');B,bh=tree(b/'src')
assert A.keys()==B.keys()
changed=[n for n in sorted(A) if A[n]!=B[n]]
assert changed==['so3lver/core/comp_operator.jl'],changed
assert ah=='5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b'
assert bh=='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
assert B[changed[0]]=='93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600'
assert A['so3lver/core/seg_operator.jl']==B['so3lver/core/seg_operator.jl']=='a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6'
assert sha(a/'Project.toml')==sha(b/'Project.toml')
print(json.dumps(dict(accepted=True,baseline_tree=ah,candidate_tree=bh,changed_files=changed),indent=2))
