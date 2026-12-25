from cross_derive import *
path='/mnt/research/inputs/vst_mixing/AutoEqu_O5_VST.txt'
labels=['vvvv','ssvv','vssv','vsvs','stvv','vtsv','vsvt','ttvv','vttv','vtvt','ssss','sstt','tsst','tsts','tstt','tttt']
mine=mine_all(labels)
REPOF={'s':'1','v':'5','t':'14'}; XOF={v:k for k,v in REPOF.items()}
def triple(pair,r):
    return tuple(sorted(pair+(XOF[r],)))
def my_single(row):
    out={}
    for k,v in row.items():
        if k[2]=='Id' or k[3]!=1 or k[2] not in XOF: continue
        t1=triple(k[4][0],k[2]); t2=triple(k[5][0],k[2])
        key=(k[0],k[1],XOF[k[2]])+tuple(sorted([t1,t2]))
        out[key]=out.get(key,0)+v/DR[k[2]]
    return out
mine_s=[my_single(r) for r in mine]
mine_s=[r for r in mine_s if r]
d=to_dict(load(path)); S=d['VBlock$Single']; B=d['VBlock$Single$OPEBasis']
tri=[tuple(sorted(a[2][0] for a in b[1][2])) for b in B]
print(tri)
DD={'s':1,'v':5,'t':14}
auto=[]
for e,mat in enumerate(S):
    m=mat[0]; row={}
    for a in range(5):
        for b in range(5):
            ex=m[a][b]
            if ex==0: continue
            for sym in ex.free_symbols:
                FH,lab,x=str(sym).split('|')
                c=float(ex.coeff(sym))
                Da=np.prod([DD[q] for q in tri[a]]); Db=np.prod([DD[q] for q in tri[b]])
                key=(FH[0],lab,x)+tuple(sorted([tri[a],tri[b]]))
                row[key]=row.get(key,0)+c/(Da*Db)**0.25
    auto.append(row)
res,Q,keys=residuals(auto,mine_s)
print(['%.1e'%x[0] if x else '-' for x in res])
print([x[1] for x in res if x and x[1]])
print('--- sign sensitivity (flip one single coupling) ---')
for flip in range(5):
    auto2=[]
    for row in auto:
        r2={}
        for k,v in row.items():
            n=(k[3]==tri[flip])+(k[4]==tri[flip])
            r2[k]=v*(-1)**n
        auto2.append(r2)
    res,_,_=residuals(auto2,mine_s)
    print(tri[flip], 'max residual %.2e'%max(x[0] for x in res if x))
