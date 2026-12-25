"""Research only: test low-relative-angular-momentum support against exports.

No production files modified. Independent full Ne=2 determinant-column check
uses orbital CG projectors and a first-quantized flavour tensor, not fitted
manybody matrix elements outside the small pair channels.
"""
from pathlib import Path
from itertools import combinations
import sys,json,math
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'o5_v0.0.1'))
from direct_basis import PairCache,cg,inner
from oracle.term_action import load_model,TermOperator

def add(out,a,scale):
    for mask,v in a.items():out[mask]=out.get(mask,0j)+scale*v

def difference(a,b):
    return max((abs(a.get(mask,0j)-b.get(mask,0j)) for mask in a.keys()|b.keys()),default=0.)

def bits(mask):return [i for i in range(mask.bit_length()) if mask>>i&1]

def flavour_tensor():
    u=np.eye(6,dtype=complex)
    for i in (0,2):u[i:i+2,i:i+2]=np.array([[1,1],[1j,-1j]])/np.sqrt(2)
    matrices=[]
    for a in range(5):
        m=np.zeros((6,6));m[a,5]=m[5,a]=1
        matrices.append(u.conj().T@m@u)
    return sum(np.einsum('af,bg->abfg',m,m) for m in matrices)

T=flavour_tensor()

def apply_t(state):
    out={}
    for mask,value in state.items():
        p,q=bits(mask);i,f=divmod(p,6);j,g=divmod(q,6)
        for a,b in zip(*np.nonzero(T[:,:,f,g])):
            x,y=6*i+int(a),6*j+int(b)
            if x!=y:
                dest=(1<<x)|(1<<y)
                out[dest]=out.get(dest,0j)+value*T[a,b,f,g]*(1 if x<y else -1)
    return out

def projector(state,n,J):
    out={};s2=n-1
    for mask,value in state.items():
        p,q=bits(mask);a,f=divmod(p,6);b,g=divmod(q,6)
        m=a+b-s2
        if abs(m)>J:continue
        incoming=cg(s2,2*a-s2,s2,2*b-s2,2*J,2*m)
        for i in range(n):
            j=a+b-i
            if not 0<=j<n:continue
            weight=incoming*cg(s2,2*i-s2,s2,2*j-s2,2*J,2*m)
            x,y=6*i+f,6*j+g
            if x!=y and weight:
                dest=(1<<x)|(1<<y)
                out[dest]=out.get(dest,0j)+value*weight*(1 if x<y else -1)
    return out

def main():
    cases=[]
    for n in (4,6):
        terms=load_model(n);pc=PairCache(n)
        two={name:TermOperator([t for t in terms[name] if len(t.ops)==4]) for name in ('density','gradient')}
        one={name:[t for t in terms[name] if len(t.ops)==2] for name in ('density','gradient')}
        constants={name:[t for t in terms[name] if len(t.ops)==0] for name in ('density','gradient')}
        blocks=[];u={};v={};max_channel_leak=0.
        for J in range(n):
            symmetric=(J-(n-2))%2==0
            allowed=('ss','vv','vs','st') if symmetric else ('vs','as')
            states={kind:pc.get(kind,J,J) for kind in allowed}
            states={kind:state for kind,state in states.items() if state}
            kinds=list(states)
            matrices={name:np.array([[inner(states[k],op(states[j])) for j in kinds] for k in kinds])
                      for name,op in two.items()}
            tmat=np.array([[inner(states[k],apply_t(states[j])) for j in kinds] for k in kinds])
            uu=float(np.trace(matrices['density']).real/len(kinds))
            vv=float((np.vdot(tmat,matrices['gradient'])/np.vdot(tmat,tmat)).real)
            u[J]=uu;v[J]=vv
            fit=max(float(np.max(abs(matrices['density']-uu*np.eye(len(kinds))))),
                    float(np.max(abs(matrices['gradient']-vv*tmat))))
            for kind,state in states.items():
                for name,mat in matrices.items():
                    expected={};column=kinds.index(kind)
                    for row,other in enumerate(kinds):add(expected,states[other],mat[row,column])
                    max_channel_leak=max(max_channel_leak,difference(two[name](state),expected))
            blocks.append(dict(J=J,r=n-1-J,kinds=kinds,u_density=uu,v_gradient=vv,
                               T_real=tmat.real.tolist(),density_real=matrices['density'].real.tolist(),
                               gradient_real=matrices['gradient'].real.tolist(),fit_error=fit))
        # Check diagonal onebody formula over EVERY one-particle orbital/flavour.
        shifts={}
        for name,ts in one.items():
            op=TermOperator(ts);err=0.
            for i in range(6*n):
                expected=(1/(4*math.pi) if name=='density' else -(n-1)/(4*math.pi*n)*(5 if i%6==5 else 1))
                err=max(err,difference(op({1<<i:1}),{1<<i:expected}))
            shifts[name]=dict(count=len(ts),max_formula_error=err)
        # Complete pair-space action, including arbitrary flavours/weights/M.
        max_action={'density':0.,'gradient':0.};max_projector_identity=0.;columns=0
        # Independently supplied analytic constants, not the block-fit values.
        analytic_u={n-1:n/(2*math.pi*(2*n-1)),n-2:0.}
        analytic_v={n-1:-(n-1)/(4*math.pi*(2*n-1)),n-2:(n-1)/(4*math.pi*(2*n-3))}
        coefficient_error=max(max(abs(u[J]-analytic_u.get(J,0)) for J in range(n)),
                              max(abs(v[J]-analytic_v.get(J,0)) for J in range(n)))
        for p,q in combinations(range(6*n),2):
            state={(1<<p)|(1<<q):1.};den={};grad={};identity={}
            transformed=apply_t(state)
            for J in range(n):
                pj=projector(state,n,J);add(identity,pj,1)
                if n-1-J<=1:
                    add(den,pj,analytic_u[J]);add(grad,projector(transformed,n,J),analytic_v[J])
            max_projector_identity=max(max_projector_identity,difference(identity,state))
            max_action['density']=max(max_action['density'],difference(den,two['density'](state)))
            max_action['gradient']=max(max_action['gradient'],difference(grad,two['gradient'](state)))
            columns+=1
        record=dict(Norb=n,blocks=blocks,onebody=shifts,constant_term_count={k:len(v) for k,v in constants.items()},
                    two_body_columns_checked=columns,max_pair_channel_leakage=max_channel_leak,
                    full_Ne2_action_max_errors=max_action,max_projector_completeness_error=max_projector_identity,
                    analytic_radial_coefficient_max_error=coefficient_error,
                    radial_coefficients_times_pi=[dict(J=b['J'],r=b['r'],u_pi=b['u_density']*math.pi,
                                                       v_pi=b['v_gradient']*math.pi) for b in blocks])
        cases.append(record)
        assert max(max_action.values())<1e-12 and coefficient_error<1e-12 and max_channel_leak<1e-12
        assert max(x['max_formula_error'] for x in shifts.values())<1e-12
        assert max(b['fit_error'] for b in blocks)<1e-12
        print(json.dumps({k:v for k,v in record.items() if k!='blocks'},indent=2),flush=True)
    (Path(__file__).parent/'low_pseudopotential_verification.json').write_text(json.dumps(cases,indent=2)+'\n')

if __name__=='__main__':main()
