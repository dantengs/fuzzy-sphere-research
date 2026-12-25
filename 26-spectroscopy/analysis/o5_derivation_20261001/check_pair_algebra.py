"""Independent dense tiny-Fock check of proposed Fock-free pair identities.

Only a derivation test: no production files imported or modified.
All source coefficients are formal squarefree multivariate coefficients.
"""
from pathlib import Path
from math import factorial
import json
import numpy as np

RNG = np.random.default_rng(20261001)

def anti(m):
    z=RNG.normal(size=(m,m))+1j*RNG.normal(size=(m,m))
    return (z-z.T)/np.sqrt(2*m)

def annihilators(m):
    out=[]
    for i in range(m):
        c=np.zeros((1<<m,1<<m),complex)
        for mask in range(1<<m):
            if mask>>i&1:
                c[mask^(1<<i),mask]=(-1)**((mask&((1<<i)-1)).bit_count())
        out.append(c)
    return out

def creator(a,cs):
    return sum(a[i,j]*cs[i].conj().T@cs[j].conj().T/2
               for i in range(len(cs)) for j in range(len(cs)))

def onebody(h,cs):
    return sum(h[i,j]*cs[i].conj().T@cs[j]
               for i in range(len(cs)) for j in range(len(cs)))

def ket(aa,cs):
    v=np.eye(1<<len(cs),dtype=complex)[:,0]
    for a in reversed(aa):
        v=creator(a,cs)@v
    return v

def scalar_poly_mul(p,q):
    out={}
    for i,a in p.items():
        for j,b in q.items():
            if not i&j:
                out[i|j]=out.get(i|j,0)+a*b
    return out

def matrix_poly_mul(p,q):
    out={}
    for i,a in p.items():
        for j,b in q.items():
            if not i&j:
                value=a@b
                out[i|j]=out.get(i|j,0)+value
    return out

def formal_overlap(bb,aa):
    """Coefficient of all y_i x_j in exp(1/2 Tr log(I+WZ)).

    Each source appears once in the requested coefficient, so work modulo
    x_i^2=y_i^2=0; this discards no term that contributes to that coefficient.
    """
    r=len(aa)
    if not r:
        return 1.+0j
    wz={(1<<i)|(1<<(r+j)):b.conj().T@a for i,b in enumerate(bb) for j,a in enumerate(aa)}
    log={}
    power=wz
    for k in range(1,r+1):
        for mask,value in power.items():
            log[mask]=log.get(mask,0)+(-1)**(k+1)*np.trace(value)/(2*k)
        power=matrix_poly_mul(power,wz)
    exp={0:1.}
    power={0:1.}
    for k in range(1,r+1):
        power=scalar_poly_mul(power,log)
        for mask,value in power.items():
            exp[mask]=exp.get(mask,0)+value/factorial(k)
    return exp.get((1<<(2*r))-1,0.)

def transform(h,a):
    return h@a+a@h.T

def overlap_e(bb,aa,h):
    out=0j
    for j,a in enumerate(aa):
        replaced=list(aa); replaced[j]=transform(h,a)
        out+=formal_overlap(bb,replaced)
    return out

def overlap_ee(bb,aa,h,g):
    # E(h) E(g): E(g) acts first, including same-pair nested replacement.
    out=0j
    for j,a in enumerate(aa):
        replaced=list(aa);replaced[j]=transform(g,a)
        out+=overlap_e(bb,replaced,h)
    return out

def relative(a,b):
    return float(np.linalg.norm(a-b)/max(1.,float(np.linalg.norm(a)),float(np.linalg.norm(b))))

def main():
    maxima={k:0. for k in ('pair_commutator','onebody_pair_commutator','quartic_identity',
                           'r2_closed_overlap','formal_overlap_r1_r2_r3',
                           'onebody_via_overlap','quartic_via_overlap')}
    counts={k:0 for k in maxima}
    def check(name,a,b):
        err=relative(a,b)
        maxima[name]=max(maxima[name],err); counts[name]+=1
        assert err<3e-12,(name,err)
    for m in (4,6):
        cs=annihilators(m)
        ident=np.eye(1<<m)
        for trial in range(8):
            a,b=anti(m),anti(m)
            h=(RNG.normal(size=(m,m))+1j*RNG.normal(size=(m,m)))/np.sqrt(m)
            pc,pb=creator(a,cs),creator(b,cs).conj().T
            eh=onebody(h,cs)
            check('pair_commutator',pb@pc-pc@pb,
                  np.trace(b.conj().T@a)/2*ident-onebody(a@b.conj().T,cs))
            check('onebody_pair_commutator',eh@pc-pc@eh,creator(transform(h,a),cs))
            for r in (1,2,3):
                aa=[anti(m) for _ in range(r)];bb=[anti(m) for _ in range(r)]
                va,vb=ket(aa,cs),ket(bb,cs)
                overlap=np.vdot(vb,va)
                check('formal_overlap_r1_r2_r3',overlap,formal_overlap(bb,aa))
                check('onebody_via_overlap',np.vdot(vb,eh@va),overlap_e(bb,aa,h))
                if r==2:
                    b1,b2=(b.conj().T for b in bb);a1,a2=aa
                    t11=np.trace(b1@a1)/2;t12=np.trace(b1@a2)/2
                    t21=np.trace(b2@a1)/2;t22=np.trace(b2@a2)/2
                    closed=t11*t22+t12*t21-(np.trace(b1@a1@b2@a2)+np.trace(b1@a2@b2@a1))/2
                    check('r2_closed_overlap',overlap,closed)
                for _ in range(3):
                    i,j,k,l=RNG.integers(0,m,size=4)
                    eik=np.zeros((m,m));eik[i,k]=1
                    ejl=np.zeros((m,m));ejl[j,l]=1
                    eil=np.zeros((m,m));eil[i,l]=1
                    quartic=cs[i].conj().T@cs[j].conj().T@cs[l]@cs[k]
                    decomposed=onebody(eik,cs)@onebody(ejl,cs)-(k==j)*onebody(eil,cs)
                    check('quartic_identity',quartic,decomposed)
                    via=overlap_ee(bb,aa,eik,ejl)-(k==j)*overlap_e(bb,aa,eil)
                    check('quartic_via_overlap',np.vdot(vb,quartic@va),via)
    result={'seed':20261001,'modes':[4,6],'complex_antisymmetric_pairs':True,
            'h_arbitrary_complex_not_assumed_Hermitian':True,'counts':counts,
            'max_relative_errors':maxima,'threshold':3e-12,'passed':True,
            'notes':['M=4,r=3 includes overfilled pair products that vanish',
                     'Sources are separately labelled squarefree formal variables',
                     'No determinant square root or matrix logarithm evaluated numerically',
                     'No production files imported']}
    path=Path(__file__).with_name('pair_algebra_verification.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
