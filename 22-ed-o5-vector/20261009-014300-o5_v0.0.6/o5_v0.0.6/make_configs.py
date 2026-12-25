from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'o5_v0.0.1'))
from count_irreps import weights
for n in (4,10):
    w=weights(n);jobs=[]
    for L in range(4):
        for q1,p,name in ((0,0,'neutral'),(1,1,'vector'),(2,0,'tensor')):
            d=w.get((2*L,q1,0,p),0)-w.get((2*L+2,q1,0,p),0)
            assert d>0
            ident=f'n{n}_L{L}_{name}'
            cfg=dict(n=n,L=L,q1=q1,q2=0,p=p,expected_dimension=d,
                requested_states=24 if n==10 else 4,guard_states=8 if n==10 else 2,
                blocksize=24,ncv=192,tolerance=1e-10,maxiter=800,cluster_tolerance=1e-8,
                dense_limit=1000,seed=20261006+10*L+q1,native_threads=64 if n==10 else 4,
                workers=64 if n==10 else 4)
            folder=ROOT/'configs';folder.mkdir(exist_ok=True)
            path=folder/(ident+'.toml')
            path.write_text('\n'.join(f'{k} = {v!r}' for k,v in cfg.items())+'\n',encoding='utf8')
            jobs.append(dict(id=ident,config=path.relative_to(ROOT).as_posix(),L=L,family=name,dimension=d))
    (ROOT/f'plan_n{n}.json').write_text(json.dumps(dict(n=n,jobs=jobs,execution='strictly serial, fresh solve and label processes; raw OPE after L0'),indent=2)+'\n')
print('Prepared N4 and N10 plans:12 blocks each')
