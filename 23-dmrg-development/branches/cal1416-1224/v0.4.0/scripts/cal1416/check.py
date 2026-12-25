"""Regression against the open N=6 DMRG, real parent receipts and N=16 operator build."""
from pathlib import Path
import sys
from campaign import POINTS,OLD,ROLES,decide
from plans import identity
from policy import read,need,digest

if sys.argv[1]=='before':
    from spin_dmrg.channels import Model
    from fsdmrg import model
    from fsdmrg.run import op_builders
    import solve14,move
    need(Path(solve14.__file__).resolve()==Path("probe/solve14.py").resolve()
         and Path(move.__file__).resolve()==Path("scripts/fastg/move.py").resolve(),"wrong solver")
    for tag,(n,g) in POINTS.items():
        for role in ROLES:
            p,m,parent,old,fp=identity(Path(tag),role,"preflight",4 if n==6 else 32)
            need((n==14)==bool(parent) and m['g']==g, 'identity mismatch')
            target=p['caps'][role][-1]
            row=dict(M=target,sweeps=8,stable=False,L2=[0.],C2=[0.],energy=[0.])
            need(decide(p,role,row)=='repeat','lost continuation')
        if n==16:
            aux=Model(n,g,8.)
            phys=Model(n,g,0.)
            need(aux.N==phys.N==n and aux.g==phys.g==g and phys.words and aux.words,'N16 model')
            ops={k:v() for k,v in op_builders(n,g).items() if k in ('H','L2','C2')}
            need(len(ops)==3 and all(op.two for op in ops.values()),'N16 AB operators')
            print("N16_OPERATORS",tag,g,len(phys.words),len(aux.words))
elif sys.argv[1]=='after':
    for role in ROLES:
        data=read(Path('qa6')/role/'result.json')
        row=data['rows'][-1]
        old=read(OLD/'smallq'/role/'result.json')['rows'][-1]
        need((old['M'],old['sweeps'])==(row['M'],row['sweeps']),'different QA budgets')
        err=max(abs(a-b) for k in ('energy','slope','L2','C2') for a,b in zip(old[k],row[k]))
        print('DMRG_CHECK',role,err,row['action'])
        need(row['action']=='finish' and row['stable'] and row['labels'] and err<1e-8,'small regression')
    with open('logs/qa.pass','x') as f:
        print(digest('frozen.sha256'),file=f)
else:
    raise ValueError('unknown check')
