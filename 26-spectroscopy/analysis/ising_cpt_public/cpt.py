"""Fig.10/11 checks and Rychkov scalar-family first-order matrix elements."""
import numpy as np
import csv
from extract import write
from scipy.interpolate import PchipInterpolator
def rows(name):
    return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(open(name+'.csv',encoding='utf8'))]
REF=np.array([.518148806,1.41262528])
# Order e, e', C4, T'. Multiply by 4 pi q_l absorbed in u for all models.
CB=np.array([[1.05185373,1.53244304],[.05304,1.5362],[.069076,.24792],[.0105745,.69023]])
HS=np.array([REF[1],3.82951,5.022665,5.50915])
LL=np.array([0.,0.,20.,6.])
TRAIN=['s','e','s1','s22']
HOLD=['e1','e22','s33']
HARD=['s20','e20','s31','e31','e33']
TAGS=TRAIN+HOLD+HARD
def matrices(d,fs=CB,six=False):
    h=HS.copy();h[0]=d[1]
    ell2=LL
    if six:
        h=np.r_[h,7.028488];ell2=np.r_[LL,42.]
        fs=np.vstack([fs,[.0157416,.066136]]) if len(fs)==4 else fs
    else:fs=fs[:4]
    c=h*(h-3)+ell2
    q=ell2*(h-1)*(h-2)
    a=[]; base=[]
    for tag in TAGS:
        i=int(tag[0]=='e');v=d[i]
        k=0 if len(tag)==1 else int(tag[1])
        base.append(v+k)
        coef={'':1,'1':1+c/(6*v),
              '20':1+(c*c+c*(8*v-2)-4*q)/(12*v*(2*v-1)),
              '22':1+(c*c+10*c*(2*v+1)+2*q)/(60*v*(v+1)),
              '31':1+(c**3+c*c*(22*v+6)+20*c*(6*v*v+2*v-1)-4*q*(c+14*v+8))/(120*v*(v+1)*(2*v-1)),
              '33':1+(c**3+c*c*(42*v+46)+140*c*(3*v*v+6*v+2)+2*q*(3*c+42*v+44))/(840*v*(v+1)*(v+2))}[tag[1:]]
        a.append(fs[:,i]*coef)
    return np.array(base),np.stack(a),h
def ffks():
    raw=rows('ope_raw')
    x=[1/r['N'] for r in raw]
    y=np.array([[[r[t+a] for t in ['ss','ee']] for a in ['e','ep','C','Tp','e6']] for r in raw])
    y*=np.array([1,-1,1/4,1/2,1/8])[None,:,None]
    yfit={}
    export=[]
    for n in [3,5,9]:
        f=np.polyfit(x[-n:],y[-n:].reshape(n,-1),1)[1].reshape(5,2)
        alt=np.polyfit(x[-n:],[r['sse_alt'] for r in raw[-n:]],1)[1]
        yfit[n]=f
        for op,ref,a in zip(['e','ep','C','Tp','e6'],np.vstack([CB,[.0157416,.066136]]),f):
            export.append(dict(window=n,operator=op,fss=a[0],fee=a[1],ss_CB=ref[0],ee_CB=ref[1],ss_alt=alt if op=='e' else ''))
    write("ope_intercepts",export)
    return yfit
def four(r):
    base,m,_=matrices(REF)
    x=np.linalg.solve(np.c_[base[:4],m[:4,:3]],np.array([r[k] for k in TRAIN]))
    return x[1:]/x[0]
def reproduction():
    base,m,h=matrices(REF)
    checks=[]
    fields=[]
    for r in rows('fig10'):
        a,b=np.linalg.solve(np.c_[base,m[:,0]][[0,2]], [r['s'],r['s1']])
        u=b/a
        fields.append(dict(h=r['h'],v_over_vplot=a,u=u,**dict(zip(['u_extended','w','z'],four(r)))))
        C=h[0]*(h[0]-3)
        pred=dict(zip(TAGS,base+u*m[:,0]))
        pred.update(T=3+u*.9008803,T2=4+u*.9008803*(1+C/6),T3=4+u*.9008803*(1+C/42))
        for k,v in pred.items():
            checks.append(dict(h=r['h'],level=k,source_thin=r['thin_'+k],pred=v,diff=v-r['thin_'+k],source_ED=r[k],resid_ED=v-r[k]/a))
    write('reproduction',checks)
    assert max(abs(r['diff']) for r in checks)<1e-6
    write('fig10_couplings',fields)
    print('h0 minimal,extended',*[np.interp(0,[r[k] for r in fields],[r['h'] for r in fields]) for k in ['u','u_extended']])
    print('max diff thin',[(k,round(max(abs(x['diff']) for x in checks if x['level']==k),8)) for k in pred])
    f11=rows('fig11'); comp=[]
    for r in rows('spectrum'):
        u,w,z=four(r); n=r['N']
        o=dict(N=n,u=u,w=w,z=z)
        t=[q for q in f11 if q['N']==n and q['V0']==4.75]
        if t:
            for k in ['u','w','z']:
                o[k+'_11']=float(PchipInterpolator([q['h'] for q in t],[q[k] for q in t])(3.16))
                o[k+'_diff']=o[k]-o[k+'_11']
        comp.append(o)
    print('N16',comp[10])
    print('N32',comp[-1])
    write('fig8_couplings',comp)
    assert max(abs(q.get(k+'_diff',0)) for q in comp for k in ['u','w','z'])<5e-5
    roots=[]
    for v in (2.5,4.75,6):
        for n in range(6,17,2):
            t=[r for r in f11 if r['N']==n and r['V0']==v]
            hp=[r['h'] for r in t]
            u=[r['u'] for r in t]
            rr=PchipInterpolator(hp,u).roots(extrapolate=False)
            if not len(rr): roots.append(dict(V0=v,N=n,h0='',w='',z=''));continue
            root=rr.item()
            o=dict(V0=v,N=n,h0=root,h_linear=np.interp(0,u,hp))
            for k in ('w','z'):o[k]=float(PchipInterpolator(hp,[r[k] for r in t])(root))
            roots.append(o)
            if n==16:print('zero',o)
    write('fig11_roots',roots)
if __name__=='__main__':
    reproduction(); print(ffks()[3])

