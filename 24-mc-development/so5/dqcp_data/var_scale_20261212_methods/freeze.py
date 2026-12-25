"""Record fitted outputs before read-only external comparison."""
from project import OUT,D,read,write,sha
def hashes():
    files=['design.md','project','scalar','stress','robust','rotation','moment_fit','matrix_results','lag_results']
    files=[OUT/(s if s.endswith('.md') else s+'.json') for s in files]
    files+=sorted(x for x in OUT.glob('*.py') if x.name!='compare.py')
    files+=[D/'new8.npz',D/'new12.npz',D/'paired.json']
    return {p.relative_to(OUT.parent).as_posix():sha(p) for p in files}
if __name__=='__main__':
    assert len(read(OUT/'rotation.json')['12'])==4
    path=OUT/'fits.sha256.json'
    new=hashes()
    if path.exists():assert read(path)==new,'Keep the previous freeze intact. For a fresh study, use a fresh output folder.'
    else:write(path,new)
    print(sha(path))
