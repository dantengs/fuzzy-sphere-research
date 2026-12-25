"""Hash-check checkpoints, keep sufficient statistics. No fit or reference files."""
import sys,json,hashlib
from pathlib import Path
from frontend import analysis
import numpy as np

out=Path(sys.argv[1]); out.mkdir(exist_ok=False)
plans={384:("1a1e27a399868ff320bbe1a6815ee8d54d7ab9b7f639bdfd038f3e01740642e1","9c4e2f1c26ecd47a1343a48701722b28bb967658afc9655a827150d36afc0d0f"),
       192:("440cff7f089190df1c04fd5201ec6ca137650a5f71fd8e4d27c8c39c7443f1eb","967e52395dc16388bc61f193b43d31bf331e36d0bb7c808b3fa24106a94bf421")}
fields=set()
for L,root in zip(plans,map(Path,sys.argv[2:]),strict=True):
    meta=[]
    for name,h in zip(['plan','seal'],plans[L]):
        b=(root/(name+'.json')).read_bytes()
        assert hashlib.sha256(b).hexdigest()==h
        meta.append(json.loads(b))
    plan,seal=meta
    assert seal['plan']==plans[L][0]
    for n in (8,12):
        p=plan['points'][str(n)]
        cfg=p['config']
        assert cfg['g']==1 and cfg['dt']==.04 and cfg['slices']==L and cfg['n']==n
        assert cfg['relatives']==list(range(0,n,2))
        assert cfg['pairs']==[[L//2-j,L//2+j] for j in range(17)]
        m=384 if L==384 else 16
        assert sorted(p['train']+p['hold'])==list(range(m))
        xs=analysis._checked([analysis._load(root/'runs'/f'n{n}-{i:04d}') for i in range(m)])
        assert cfg==xs[0][0]['config']
        assert [x[1] for x in xs]==[s['chain'] for s in seal['chains'][str(n)]]
        hashes=np.stack([x[3]['field_sha256'] for x in xs]).reshape(-1,32)
        hs=set(np.ascontiguousarray(hashes).view('V32').ravel().tolist())
        assert len(hs)==m*288 and fields.isdisjoint(hs)
        fields.update(hs)
        z={k:np.asarray([[x[2][b][k] for b in analysis.BLOCKS] for x in xs]) for k in
           ['weight','singlet_one','singlet_two','energy','m2']}
        np.savez_compressed(out/f'n{n}_l{L}.npz',**z,train=np.array(p['train'],int),hold=np.array(p['hold'],int))
        print(n,L,m,len(fields),flush=True)
