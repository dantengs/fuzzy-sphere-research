from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'o5_v0.0.1'))
from count_irreps import weights,DEN
rows=[];singlets=[]
for n in (6,8,9,10):
    w=weights(n)
    parent=w.get((0,0,0,0),0)
    target=parent-w.get((2,0,0,0),0)
    rows += [f'n{n}_M0 = {parent}',f'n{n}_L0 = {target}']
    singlet=sum(c*(w.get((0,x,y,0),0)-w.get((2,x,y,0),0)) for (x,y),c in DEN.items())
    singlets.append(dict(Norb=n,L0_Q0_even_dimension=target,SO5_singlet_even_multiplicity=singlet,
        kind='exact integer character count only; R-block implementation absent'))
(ROOT/'counts.toml').write_text('\n'.join(rows)+'\n',encoding='utf8')
(ROOT/'singlet_counts.json').write_text(json.dumps(singlets,indent=2)+'\n',encoding='utf8')
print('\n'.join(rows))
