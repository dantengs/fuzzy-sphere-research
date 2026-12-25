"""Signed diagonal R x 14 -> R CG certificates from tensor geometry.

Runtime reduction reads only the JSON certificate.  The offline generator uses
numeric orthonormal SO(5) tensor bases (never pickle) and does not read any OPE
matrix element or fit.  A unique invariant is required; multiplicity is blocked.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

SCHEMA = 'signed-diagonal-tensor-CG-v1'
TOL = 1e-10
DIM = {'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
C2 = {'1':0,'5':2,'10':3,'14':5,'30':9,'35':6,'35p':8,'55':14,'81':10}
SECTORS = {'s0_s0':(0.,0.),'half':(.5,.5),'s1_s1':(1.,1.),'s2_s2':(2.,2.),
           's0_s1':(0.,1.),'s0_s2':(0.,2.),'s1_s2':(1.,2.)}
PHASE = 'positive projected tensor-sum of G=diag(-1,-1,-1,-1,4)/sqrt(20); STF trace phase positive'


def near(a,b,tol=TOL):
    return bool(np.isfinite(a) and np.isfinite(b) and abs(float(a)-float(b))<=tol*max(1.,abs(float(b))))


def stf2_basis(n=5):
    rows=[]
    for i in range(n):
        for j in range(i+1,n):
            a=np.zeros((n,n));a[i,j]=a[j,i]=1/math.sqrt(2);rows.append(a)
    for k in range(1,n):
        d=np.zeros(n);d[:k]=1/math.sqrt(k*(k+1));d[k]=-k/math.sqrt(k*(k+1));rows.append(np.diag(d))
    return np.asarray(rows)


def fundamental_generators():
    out=[]
    for a in range(5):
        for b in range(a+1,5):
            g=np.zeros((5,5));g[a,b]=1;g[b,a]=-1;out.append(g)
    return out


def tensor_sum_action(matrix,rank,basis):
    if rank==0:return np.zeros_like(basis)
    tensor=basis.reshape((5,)*rank+(basis.shape[1],));acted=np.zeros_like(tensor)
    for axis in range(rank):
        term=np.tensordot(matrix,tensor,axes=(1,axis));acted+=np.moveaxis(term,0,axis)
    return acted.reshape(basis.shape)


def projected_tensor_sum(matrix,rank,basis):
    return basis.T@tensor_sum_action(matrix,rank,basis)


def _sector_space(rho,basis_ops,sector):
    # Restrict simultaneous SU(2)_A/B Casimirs.  The full SO(4) irrep, rather
    # than a convention-dependent highest-weight vector, determines the sign.
    sA,sB=SECTORS[sector]
    so4=[]
    rank,basis=basis_ops
    for group in [
        [(1,2,0,3,1),(2,0,1,3,1),(0,1,2,3,1)],
        [(1,2,0,3,-1),(2,0,1,3,-1),(0,1,2,3,-1)]]:
        gs=[]
        for a,b,c,d,sgn in group:
            g=np.zeros((5,5));g[a,b]+=.5;g[b,a]-=.5;g[c,d]+=.5*sgn;g[d,c]-=.5*sgn
            gs.append(projected_tensor_sum(g,rank,basis))
        so4.append(gs)
    ops=[-sum(g@g for g in gs) for gs in so4]
    V=np.eye(basis.shape[1])
    for op,target in zip(ops,[sA*(sA+1),sB*(sB+1)]):
        if not V.shape[1]:break
        w,v=np.linalg.eigh((V.T@op@V+(V.T@op@V).T)/2)
        V=V@v[:,abs(w-target)<1e-7]
    expected=round((2*sA+1)*(2*sB+1))
    return V,expected


def certify_rep(name,rank,basis,magnitude_cg=None,sectors=None):
    """Generate reusable signs for all SO(4) sectors of one representation.

    A_R(Q)=B_R^T(sum_slot Q)B_R is an SO(5)-equivariant 14 tensor.  For a unique
    nonzero R in R x 14, Schur's lemma gives sum_A A_R(E_A)^T A_R(E_A)=s^2 I.
    Thus U_(x,A),z=A_R(E_A)_(z,x)/s is an isometric CG, with an explicit phase.
    """
    basis=np.asarray(basis,float);dim=DIM[name];gens=fundamental_generators();E=stf2_basis()
    if basis.shape!=(5**rank,dim):raise ValueError(f'invalid_numeric_basis_shape:{name}')
    rho=[projected_tensor_sum(g,rank,basis) for g in gens]
    orth=float(np.max(abs(basis.T@basis-np.eye(dim))))
    caserr=float(np.max(abs(-sum(g@g for g in rho)/2-C2[name]*np.eye(dim))))
    invariant=max(float(np.max(abs(tensor_sum_action(g,rank,basis)-basis@gr))) for g,gr in zip(gens,rho))
    # Independently count the target Casimir eigenspace; no metadata shortcut.
    # Direct representation action on symmetric matrices is [g,E_B].
    rho14=[np.einsum('Aij,Bij->AB',E,np.asarray([g@e-e@g for e in E])) for g in gens]
    product=(C2[name]+5)*np.eye(dim*14)-sum(np.kron(g,h) for g,h in zip(rho,rho14))
    ev=np.linalg.eigvalsh((product+product.T)/2)
    eigdim=int(np.sum(abs(ev-C2[name])<1e-7));multiplicity=eigdim/dim
    checks={'orthogonality_max':orth,'Casimir_max':caserr,'generator_subspace_invariance_max':invariant,'target_eigenspace_dim':eigdim,
            'target_dimension':dim,'multiplicity':multiplicity}
    if max(orth,caserr,invariant)>TOL:raise ValueError(f'representation_geometry_failed:{name}:{checks}')
    entries={};use_sectors=sectors or SECTORS
    if eigdim!=dim:
        status='representation_forbidden' if eigdim==0 else 'irrep_multiplicity_unresolved'
        for sector in use_sectors:
            entries[f'{name}|14|{name}|{sector}']={'status':status,'multiplicity':multiplicity,'signed_factor':None,'factor':None}
        return {'checks':checks,'entries':entries}
    operators=np.asarray([projected_tensor_sum(e,rank,basis) for e in E])
    gram=sum(a.T@a for a in operators);scale2=float(np.trace(gram)/dim)
    if scale2<1e-24:
        for sector in use_sectors:entries[f'{name}|14|{name}|{sector}']={'status':'covariant_candidate_zero','factor':None,'signed_factor':None}
        return {'checks':checks,'entries':entries}
    schur=float(np.max(abs(gram/scale2-np.eye(dim))))
    covariance=0.
    for g,dg in zip(rho,rho14):
        lhs=np.asarray([g@a-a@g for a in operators])
        rhs=np.einsum('BA,Bij->Aij',dg,operators)
        covariance=max(covariance,float(np.max(abs(lhs-rhs))))
    checks.update(Schur_isometry_max=schur,covariance_max=covariance,Schur_scale=math.sqrt(scale2))
    if max(schur,covariance)>TOL:raise ValueError(f'invariant_geometry_failed:{name}:{checks}')
    G=np.diag([-1.,-1.,-1.,-1.,4.])/math.sqrt(20)
    TG=projected_tensor_sum(G,rank,basis)/math.sqrt(scale2)
    for sector in use_sectors:
        key=f'{name}|14|{name}|{sector}';V,expected=_sector_space(rho,(rank,basis),sector)
        entry={'status':'sector_component_absent_or_nonunique','factor':None,'signed_factor':None,
               'sector_dimension':V.shape[1],'expected_sector_dimension':expected,'multiplicity':1}
        if V.shape[1]==expected:
            restricted=V.T@TG@V;v=float(np.trace(restricted)/expected)
            scalarerr=float(np.max(abs(restricted-v*np.eye(expected))))
            if scalarerr>TOL:raise ValueError(f'SO4_scalar_test_failed:{key}:{scalarerr}')
            entry.update(sector_scalar_max=scalarerr)
            if abs(v)<=1e-12:entry['status']='component_zero'
            else:
                entry.update(status='certified_unique_invariant',factor=abs(v),signed_factor=v,
                  sign=1 if v>0 else -1,phase_definition=PHASE,
                  invariant_id=f'projected_tensor_sum_R{name}_14_R{name}')
                old=(magnitude_cg or {}).get('factors',{}).get(key,{})
                if old.get('status') in ('supported','validated','ok'):
                    error=abs(abs(v)-float(old['factor']));entry['magnitude_reference_error']=error
                    if not near(abs(v),old['factor']):raise ValueError(f'CG_magnitude_mismatch:{key}:{v}:{old}')
                else:entry['magnitude_reference_status']=old.get('status','not_in_previous_table')
        entries[key]=entry
    return {'checks':checks,'entries':entries}


def load_certificates(path,cg_file=None):
    path=Path(path)
    if not path.exists():return {'schema':SCHEMA,'entries':{},'status':'missing_certificate'}
    data=json.loads(path.read_text(encoding='utf-8'))
    if data.get('schema')!=SCHEMA or data.get('all_geometry_checks_passed') is not True:
        raise ValueError('invalid_signed_CG_certificate')
    if cg_file is not None:
        digest=hashlib.sha256(Path(cg_file).read_bytes()).hexdigest()
        if digest!=data.get('magnitude_cg_sha256'):raise ValueError('signed_CG_magnitude_table_hash_mismatch')
    return data


def signed_factor(certificate,rep,sector):
    key=f'{rep}|14|{rep}|{sector}';entry=(certificate or {}).get('entries',{}).get(key,{})
    if entry.get('status')!='certified_unique_invariant':return None,entry.get('status','signed_CG_unverified'),entry
    value=entry.get('signed_factor');mag=entry.get('factor')
    if not isinstance(value,(int,float)) or not isinstance(mag,(int,float)) or not near(abs(value),mag) or abs(value)<1e-12:
        raise ValueError(f'invalid_signed_CG_factor:{key}')
    return float(value),'certified_unique_invariant',entry


def generate(basis_file,cg_file,out_file):
    basis_file=Path(basis_file);cg_file=Path(cg_file);out_file=Path(out_file)
    cg=json.loads(cg_file.read_text(encoding='utf-8'));allentries={};checks={}
    with np.load(basis_file,allow_pickle=False) as archive:
        for name in DIM:
            result=certify_rep(name,int(archive['k_'+name]),archive['B_'+name],cg)
            allentries.update(result['entries']);checks[name]=result['checks']
    data={'schema':SCHEMA,'all_geometry_checks_passed':True,'phase_definition':PHASE,
      'proof':'A_R(Q)=B_R^T sum_slot(Q) B_R; unique R in R x 14; Schur-normalized isometric CG; simultaneous SO4 Casimir sector',
      'scope':'diagonal spatial-spin-zero R x tensor14 -> R only; no multiplicity resolution or odd-spatial-spin certificate',
      'magnitude_cg_sha256':hashlib.sha256(cg_file.read_bytes()).hexdigest(),
      'numeric_basis_sha256':hashlib.sha256(basis_file.read_bytes()).hexdigest(),
      'numeric_basis_file':basis_file.name,'numeric_basis_loading':'allow_pickle=False',
      'geometry_checks':checks,'entries':allentries}
    out_file.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--basis',required=True);p.add_argument('--cg',required=True);p.add_argument('--out',required=True)
    args=p.parse_args();result=generate(args.basis,args.cg,args.out)
    print(json.dumps({'entries':len(result['entries']),'certified':sum(r['status']=='certified_unique_invariant' for r in result['entries'].values()),'all_geometry_checks_passed':True}))
