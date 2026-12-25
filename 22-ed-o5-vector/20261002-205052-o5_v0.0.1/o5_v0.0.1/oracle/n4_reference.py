"""Bounded independent parent-Fock oracle, expressly limited to N=4.

This intentionally different validation algorithm is never production basis
construction and never applies to N=6. It uses no direct-basis implementation.
"""
from itertools import combinations
from pathlib import Path
import json
import time
import numpy as np
from term_action import TermOperator, hamiltonian_terms, load_model

CHANNELS = {"singlet":(0,0,0,1),"vector":(1,0,2,-1),
            "tensor14":(2,0,5,1),"adjoint10":(1,1,3,1)}
N=4
U1=0.197
H1=-0.0985

def fock_sectors():
    sectors={}
    w1=(1,-1,0,0,0,0); w2=(0,0,1,-1,0,0)
    for modes in combinations(range(6*N),N):
        m2=sum(2*(i//6)-(N-1) for i in modes)
        q1=sum(w1[i%6] for i in modes); q2=sum(w2[i%6] for i in modes)
        parity=(-1)**sum(i%6!=5 for i in modes)
        sectors.setdefault((m2,q1,q2,parity),[]).append(sum(1<<i for i in modes))
    return sectors

def matrix(op,masks):
    index={mask:i for i,mask in enumerate(masks)}
    a=np.zeros((len(masks),len(masks)),dtype=complex)
    for j,mask in enumerate(masks):
        for dest,v in op({mask:1}).items():
            if dest not in index:
                assert abs(v)<1e-12, (dest,v)
            else:
                a[index[dest],j]+=v
    assert np.max(abs(a-a.conj().T),initial=0)<1e-12
    return (a+a.conj().T)/2

def main():
    started=time.perf_counter()
    model=load_model(N)
    operators={name:TermOperator(model[name],cache_mib=8) for name in ("L2","C2")}
    operators["H"]=TermOperator(hamiltonian_terms(N,U1,H1),cache_mib=8)
    sectors=fock_sectors()
    rows=[]
    for channel,(q1,q2,c2,parity) in CHANNELS.items():
        for L in (0,1,2):
            masks=sectors.get((2*L,q1,q2,parity),[])
            lmat=matrix(operators["L2"],masks)
            cmat=matrix(operators["C2"],masks)
            hmat=matrix(operators["H"],masks)
            lv,lu=np.linalg.eigh(lmat)
            lvectors=lu[:,abs(lv-L*(L+1))<1e-9]
            cv,cu=np.linalg.eigh(lvectors.conj().T@cmat@lvectors)
            target=lvectors@cu[:,abs(cv-c2)<1e-9]
            hred=target.conj().T@hmat@target
            eig=np.linalg.eigvalsh((hred+hred.conj().T)/2)
            lr=float(np.linalg.norm(lmat@target-L*(L+1)*target))
            cr=float(np.linalg.norm(cmat@target-c2*target))
            hr=float(np.linalg.norm(hmat@target-target@hred))
            assert max(lr,cr,hr)<1e-9
            row={"channel":channel,"L":L,"M":L,"q1":q1,"q2":q2,
                 "C2":c2,"parity":parity,"parent_dim":len(masks),
                 "dim":target.shape[1],"eigenvalues":eig.tolist(),
                 "L2_residual":lr,"C2_residual":cr,"H_invariance_residual":hr}
            rows.append(row)
            print(channel,L,len(masks),target.shape[1],eig.tolist(),flush=True)
    result={"Norb":N,"Ne":N,"U1":U1,"h1":H1,
            "coupling_purpose":"benchmark only; no criticality claim",
            "method":"independent bounded parent Fock enumeration; sequential Hermitian L2 then C2 eigenspaces; N=4 only",
            "term_source":"authoritative O5Vector model; FuzzifiED 1.3 native action checked; frozen 2.0.1 term-source coefficients exactly matched",
            "rows":rows,"elapsed_seconds":time.perf_counter()-started,
            "cache_stats":{k:op.cache_stats for k,op in operators.items()}}
    (Path(__file__).parent/"n4_spectra.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    main()
