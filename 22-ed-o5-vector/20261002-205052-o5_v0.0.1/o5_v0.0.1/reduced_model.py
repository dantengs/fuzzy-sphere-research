"""Small reduced operators, streamed assembly and restartable basis recipes."""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
import time
import numpy as np

from direct_basis import DirectBasis, LazyStates, PairCache, inner, norm, add_scaled, CHANNELS,vector_number
from oracle.term_action import TermOperator, hamiltonian_terms, load_model


def atomic_json(path, data):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    payload=(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf-8')
    temp=path.with_name(path.name+'.tmp')
    temp.write_bytes(payload)
    os.replace(temp,path)
    checksum=hashlib.sha256(payload).hexdigest()
    side=path.with_name(path.name+'.sha256')
    side_temp=side.with_name(side.name+'.tmp')
    side_temp.write_text(checksum+'\n',encoding='ascii')
    os.replace(side_temp,side)
    return checksum


def save_basis(path,basis):
    return atomic_json(path,dict(schema=1,n=basis.n,L=basis.ell,channel=basis.channel,
                      recipes=basis.states.recipes,chol_real=basis.chol.real.tolist(),
                      chol_imag=basis.chol.imag.tolist(),diagnostics=basis.diagnostics))


def _tuple_tree(x): return tuple(map(_tuple_tree,x)) if isinstance(x,list) else x


def load_basis(path,cache_mib=8,basis_cache_mib=8):
    path=Path(path)
    payload=path.read_bytes()
    expected=path.with_name(path.name+'.sha256').read_text(encoding='ascii').strip()
    if hashlib.sha256(payload).hexdigest()!=expected: raise ValueError('basis SHA-256 mismatch')
    d=json.loads(payload)
    if d['schema']!=1: raise ValueError('unsupported basis schema')
    pairs=PairCache(d['n'],int(cache_mib*1024**2),fragment_budget_bytes=int(cache_mib*1024**2))
    states=LazyStates(pairs,int(basis_cache_mib*1024**2))
    states.recipes=[(_tuple_tree(label),m,scale) for label,m,scale in d['recipes']]
    dim=len(states)
    chol=(np.array(d['chol_real'])+1j*np.array(d['chol_imag'])).reshape(dim,dim)
    return DirectBasis(d['n'],d['L'],d['channel'],states,[r[0] for r in states.recipes],chol,d['diagnostics'])


def assemble_reduced(basis:DirectBasis,operator):
    """Own one reduced output column at a time, retire H*b before the next.

    No copies of a parent-length output per worker; no many-body sparse H.
    Dense d x d reduced matrix is deliberately limited to small v0.0.1 tests.
    """
    if basis.dim>512:
        raise MemoryError('research dense reduced solver limited to dimension512')
    t=time.perf_counter()
    h=np.zeros((basis.dim,basis.dim),complex)
    peak_support=0
    for j in range(basis.dim):
        hb=operator(basis.states[j])
        peak_support=max(peak_support,len(hb))
        for i in range(basis.dim):
            h[i,j]=inner(basis.states[i],hb)
        del hb
    if basis.dim:
        inverse=np.linalg.solve(basis.chol.conj().T,np.eye(basis.dim))
        reduced=inverse.conj().T@h@inverse
    else: reduced=h
    herm=float(np.linalg.norm(reduced-reduced.conj().T)/max(1,np.linalg.norm(reduced)))
    if herm>1e-10: raise ArithmeticError(f'non-Hermitian reduced H: {herm}')
    return (reduced+reduced.conj().T)/2,dict(assembly_seconds=time.perf_counter()-t,
                 hermiticity_relative_error=herm,max_H_candidate_support=peak_support,
                 reduced_matrix_bytes=reduced.nbytes)


def relative_difference(a,b):
    residual=dict(a)
    add_scaled(residual,b,-1)
    return norm(residual)/max(1.0,norm(a),norm(b))


def verify_action_and_solve(basis,reduced,operator,*,seed=719):
    if not basis.dim: return dict(energies=[],max_full_fock_eigen_residual=0.,max_action_error=0.)
    rng=np.random.default_rng(seed)
    max_action=0.
    for _ in range(2):
        x=rng.normal(size=basis.dim)+1j*rng.normal(size=basis.dim)
        x/=np.linalg.norm(x)
        hx=operator(basis.lift(x))
        # Check outside the reduced span too; projected agreement alone is not enough.
        max_action=max(max_action,relative_difference(hx,basis.lift(reduced@x)))
    energies,vectors=np.linalg.eigh(reduced)
    max_res=0.
    for i in range(min(3,basis.dim)):
        state=basis.lift(vectors[:,i])
        hstate=operator(state)
        max_res=max(max_res,relative_difference(hstate,{k:energies[i]*v for k,v in state.items()}))
    if max(max_res,max_action)>1e-9:
        raise ArithmeticError(f'full-space action or eigenstate residual failed {max_res=} {max_action=}')
    return dict(energies=energies.tolist(),max_full_fock_eigen_residual=max_res,max_action_error=max_action)


def component_closure(basis):
    if not basis.dim: return {}
    rng=np.random.default_rng(817)
    x=rng.normal(size=basis.dim); x/=np.linalg.norm(x)
    state=basis.lift(x)
    errors={}
    for name,terms in load_model(basis.n).items():
        op=TermOperator(terms,cache_size=0)
        actual=op(state)
        errors[name]=relative_difference(actual,basis.lift(basis.project(actual)))
    expected_c2={'singlet':0,'vector':2,'tensor14':5,'adjoint10':3}[basis.channel]
    for name,value in [('C2',expected_c2),('L2',basis.ell*(basis.ell+1))]:
        actual=TermOperator(load_model(basis.n)[name],cache_size=0)(state)
        errors[name+'_eigenvalue']=relative_difference(actual,{k:value*v for k,v in state.items()})
    if max(errors.values(),default=0)>1e-9: raise ArithmeticError(errors)
    return errors
