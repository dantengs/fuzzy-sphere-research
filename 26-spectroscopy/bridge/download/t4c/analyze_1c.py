# stage-1c analysis: descendant-free combinations of the cluster 55 insertions.
import csv,sys,math,json
def det3(M): return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def solve3(A,b):
    D0=det3(A); out=[]
    for j in range(3):
        M=[row[:] for row in A]
        for i in range(3): M[i][j]=b[i]
        out.append(det3(M)/D0)
    return out,D0
c224,c442,c444=5/math.sqrt(42),7/(6*math.sqrt(5)),20/(9*math.sqrt(42))
def load(d):
    st=[(float(r['energy']),float(r['C2'])) for r in csv.DictReader(open(d+'/window_states.csv'))]
    ops={}
    for r in csv.DictReader(open(d+'/window_ops.csv')): ops.setdefault(r['op'],{})[(int(r['i'])-1,int(r['j'])-1)]=float(r['value'])
    return st,ops
def analyze(d,alpha,E0,sDforce=0):
    st,ops=load(d); idx=sorted(range(len(st)),key=lambda i:st[i][0])
    lst=lambda c:[i for i in idx if abs(st[i][1]-c)<1e-5]
    v,T=lst(0)[0],lst(5)[0]; F=lst(14); t4,D=F[0],F[1]
    Dl=lambda i:alpha*(st[i][0]-E0); d4=Dl(t4)
    Q=ops['Q']; aT=math.copysign(1,Q[(T,v)]); ZT=abs(Q[(T,v)])
    l224Q=aT*Q[(t4,T)]/(ZT*c224); a4=math.copysign(1,l224Q); l224Q=abs(l224Q)    # t4 phase: lambda_TTt4(Q) > 0
    K=math.sqrt(d4*(2*d4-1)/3); RDpred=d4*(d4-1)/math.sqrt(12*d4*(2*d4-1))
    RD=a4*Q[(D,T)]/Q[(t4,T)]/a4 if False else (Q[(D,T)])/(a4*Q[(t4,T)])
    sD=sDforce or math.copysign(1,RD)
    out=dict(N=d,Delta_t4=d4,Delta_D=Dl(D),others=[round(Dl(i),4) for i in F[2:]],K_pure=K,sD=sD,RD_Q_meas=sD*RD,RD_Q_pure=RDpred,
             l224_Q=l224Q,l442_Q=Q[(t4,t4)]/(ZT*c442))
    def lam(X):
        z=a4*X[(t4,v)]
        return dict(z=z,dz=sD*X[(D,v)]/z,l224=X[(T,T)]/(z*c224),l444=X[(t4,t4)]/(z*c444),l442=a4*aT*X[(t4,T)]/(z*c442),
                    rest=[round(X[(i,v)]/X[(t4,v)],4) for i in F[2:4]])
    names=['O01','O02','O12']
    for k in names: out[k]=lam(ops[k])
    for a,b in (('O01','O02'),('O01','O12'),('O02','O12')):
        X1,X2=ops[a],ops[b]; z1,z2=a4*X1[(t4,v)],a4*X2[(t4,v)]; e1,e2=sD*X1[(D,v)],sD*X2[(D,v)]
        beta=(K*z1-e1)/(e2-K*z2); X={k:X1[k]+beta*X2[k] for k in X1}; r=lam(X); r['beta']=beta; r['z_rel']=r['z']/z1; out[a+'+'+b]=r
    if len(F)>2:   # three operators: c1=0 and no overlap with the third C2=14 state
        E=F[2]; A=[[sD*ops[k][(D,v)]-K*a4*ops[k][(t4,v)] for k in names],[ops[k][(E,v)] for k in names],[a4*ops[k][(t4,v)] for k in names]]
        w,D0=solve3(A,[0,0,1]); X={key:sum(w[i]*ops[n][key] for i,n in enumerate(names)) for key in ops['O01']}
        r=lam(X); r['w']=list(w); out['3op']=r
    return out
if __name__=='__main__':
    d,alpha,E0=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); s=int(sys.argv[4]) if len(sys.argv)>4 else 0
    print(json.dumps(analyze(d,alpha,E0,s)))
