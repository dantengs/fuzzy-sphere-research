"""Independent Weyl-tensor (35prime) SO4(1,1) signed diagonal factor."""
import itertools,math

def weyl35_factor():
    u=[1/math.sqrt(2),1j/math.sqrt(2),0,0,0]
    S=[[u[a]*u[b] for b in range(5)] for a in range(5)]
    A=[-.5,-.5,-.5,-.5,1.]
    W={}
    for a,b,c,d in itertools.product(range(5),repeat=4):
        W[a,b,c,d]=S[a][c]*(A[b] if b==d else 0)+S[b][d]*(A[a] if a==c else 0)-S[a][d]*(A[b] if b==c else 0)-S[b][c]*(A[a] if a==d else 0)
    # Explicit algebraic Weyl symmetries, Ricci trace zero, and Bianchi.
    assert max(abs(v+W[b,a,c,d]) for (a,b,c,d),v in W.items())<1e-12
    assert max(abs(v-W[c,d,a,b]) for (a,b,c,d),v in W.items())<1e-12
    assert max(abs(sum(W[a,b,a,d] for a in range(5))) for b,d in itertools.product(range(5),repeat=2))<1e-12
    assert max(abs(W[a,b,c,d]+W[a,c,d,b]+W[a,d,b,c]) for a,b,c,d in itertools.product(range(5),repeat=4))<1e-12
    norm=sum(abs(v)**2 for v in W.values())
    gg=sum(abs(v)**2*(5*idx.count(4)-4)/math.sqrt(20) for idx,v in W.items())/norm
    # SO5 Weyl35 -> SO4 Weyl10 (zero z), mixed16 (one z), STF9 (the W above).
    g0=-4/math.sqrt(20);g1=1/math.sqrt(20)
    scale=math.sqrt(14/35*(10*g0*g0+16*g1*g1+9*gg*gg))
    return gg/scale

if __name__=='__main__':
    x=weyl35_factor();assert abs(x-math.sqrt(2/27))<1e-12;print(x)
