"""Check Codex parameter vectors with the independent evaluator used for Gemini."""
from rescore import *
from scipy.stats import chi2

def names(key,p):
    a,b,_,_,m=key
    real=('MC' in m or 'boot' in m)
    slow=('CFP' in m or 'cfp' in m or 'nordic' in m)
    stable='DQCP' in m
    assert real+slow+stable==1
    fs='nofs' not in m.lower()
    joint=b.startswith('joint')
    if b=='global':
        head=['b1','b2'] if real else ['g0','gi','k0','s']
    elif joint:
        head=['p0','p1','p2']+['h' if real else ('y' if stable else 'kappa')]
        if a=='B' and slow:head=['b','kappa','p0','p1','p2']
    elif stable:head=['r','y','p0','p1','p2']
    elif real:head=['p0','p1','p2','h']
    else:head=['g0','b','kappa','p0','p1','p2']
    if fs:head+=['omega','c0','c1','c2']
    if b=='global':
        head+=['u'+str(i) for i in range(5)] if a=='A' else ['U'+str(i) for i in range(1,17)]
    if joint and a=='B':
        for col in ('q','a','d','C','D'):
            head+=[col+str(i) for i in range(3 if col=='a' else 4)]
    return [name for name in head if name in p]

def verify():
    logs=[]
    gem=prior()
    for a in 'AB':
        arr=data(a,ROOT/a/'points.csv')
        R=correlation(a,arr)[0]
        for row in records(ROOT/a/'fits.csv'):
            key=newkey(a,row)
            p=json.loads(row['params'])
            order=names(key,p)
            x=np.array([p[n] for n in order])
            assert len(p)==int(row['k']) and len(x)==len(gem[key][1]),(key,list(p),order)
            result=score(key,x,arr,R,len(p))
            v=float(row['chi2'])
            if 'omega' in p:
                assert abs(result['omega']-float(row['omega']))<1.e-8
            if 'p' in row:
                assert abs(float(row['p'])-chi2.sf(v,int(row['n'])-len(p)))<1.e-7
            logs.append(dict(zip(('route','block','panel','Nmin','model'),key)) | result |
                        dict(submitted=v,diff=result['chi2']-v))
    save('codex_replay.csv',logs)
    assert len(logs)==298
    print('Re-evaluated',len(logs),'max absolute discrepancy',max(abs(d['diff']) for d in logs),
          'old protection rules would affect',sum(d['guard'] for d in logs))
    for r in logs:
        if abs(r['diff'])>1.e-6 or r['guard']:print(r)

if __name__=='__main__':verify()

