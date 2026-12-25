"""Independent dense replay of REAL archived N4/N6 operators and odd-N5 oracle.

This does not claim a fresh many-body run. It recomputes K2 and every exported
projected coupling from actual low-N action matrices, using explicit scalar sums
for a second contraction implementation (including complex-conjugation checks).
"""
import argparse, json, math, tomllib
from pathlib import Path
import numpy as np
from atlas_join import rows,sha,close

def matrix(path):
    rr=rows(path)
    if not rr: return np.empty((0,0),complex)
    m=np.full((max(int(r['row']) for r in rr),max(int(r['column']) for r in rr)),complex(float('nan')))
    for r in rr:
        i,j=int(r['row'])-1,int(r['column'])-1
        if np.isfinite(m[i,j]): raise ValueError('duplicate matrix coordinate')
        m[i,j]=complex(float(r['real']),float(r['imag']))
    if not np.isfinite(m).all(): raise ValueError('matrix entry missing')
    return m
def scalar_contract(bra,M,ket):
    return sum(complex(bra[i]).conjugate()*M[i,j]*ket[j] for i in range(len(bra)) for j in range(len(ket)))
def require(a,b,tol=1e-8):
    if np.max(abs(np.asarray(a)-np.asarray(b)),initial=0)>tol: raise ValueError('independent replay mismatch')
def replay(root):
    root=Path(root);metadata=tomllib.loads((root/'derived_identity.toml').read_text());N=metadata['N']
    gd=root/'exports/gamma2_L0_L0';kd=root/'exports/kk_L0_L1'
    identity=tomllib.loads((gd/'identity.toml').read_text());ks=tomllib.loads((kd/'identity.toml').read_text())
    if identity['source_sha']!=ks['source_sha'] or identity['source_run_sha']!=metadata['source_run_sha']: raise ValueError('lowN operator gauge differs')
    M=matrix(gd/'candidate1.csv');A=matrix(kd/'candidate1.csv');B=matrix(kd/'candidate2.csv')
    cal=tomllib.loads((root/'calibration.toml').read_text());coef=cal['coefficients'];D=coef[0]*A+coef[1]*B
    source=rows(kd/'source_states.csv');target=rows(kd/'target_states.csv');E=np.array([float(x['energy']) for x in source]);T=np.array([float(x['energy']) for x in target])
    tower=rows(root/'phi_phi_scalar_tower.csv');maxerr=0.;ncon=0;channels=0
    for th in (.05,.1,.25,.5):
        base=root/f'projections/threshold_{th}';Q=matrix(base/'Q_full.csv');states=rows(base/'states_full.csv')
        require(Q.conj().T@Q,np.eye(Q.shape[1]))
        for cas in (0,2,5):
            directory=base/f'C2_{cas}';ci=tomllib.loads((directory/'identity.toml').read_text());guard=tomllib.loads((directory/'guard.toml').read_text())
            si=np.array(ci['source_original_indices'],dtype=int)-1;ti=np.array(guard['target_original_indices'],dtype=int)-1
            if not len(si): continue
            K=D[np.ix_(ti,si)]*(T[ti,None]<E[None,si]-guard['lowering_energy_tolerance'])
            K2=3*K.conj().T@K;require(K2,matrix(directory/'K2.csv'),1e-7)
            ev,V=np.linalg.eigh((K2+K2.conj().T)/2);P=V[:,ev<=th];q=matrix(directory/'Q.csv')
            require(q@q.conj().T,P@P.conj().T,1e-7);channels+=1
        norms=tomllib.loads((base/'normalization.toml').read_text());keys=[s['state_key'] for s in states]
        phi=Q[:,keys.index(norms['phi_state_key'])];vac=Q[:,keys.index(norms['vacuum_state_key'])]
        norm=abs(scalar_contract(phi,M,vac));close(norm,norms['normalization'],1e-9)
        require(Q.conj().T@M@Q,matrix(base/'QGammaQ.csv'))
        selected=[r for r in tower if r['context']==f'KK_threshold_{th}']
        for r in selected:
            q=Q[:,keys.index(r['state_key'])];amp=scalar_contract(phi,M,q)
            error=abs(amp-complex(float(r['signed_amplitude_stored_gauge'])));maxerr=max(maxerr,error)
            close(error,0.,1e-9);close(float(r['finite_N_magnitude']),float(r['factor'])*abs(amp)/norm,1e-9);ncon+=1
    # Independent complex phases: scalar nested sums must agree with Q†M Q.
    phases=np.exp(1j*np.arange(M.shape[0])*.37);C=np.diag(phases);gauge=C.conj().T@M@C
    u=np.arange(1,len(M)+1)+1j*np.arange(len(M));u=u/np.linalg.norm(u)
    v=np.arange(len(M),0,-1)-.7j*np.arange(len(M));v=v/np.linalg.norm(v)
    require(scalar_contract(u,gauge,v),np.vdot(u,gauge@v),1e-12)
    # A changed normalization is detectably wrong, including a coherent row change.
    failed=False
    try: close(norm*1.01,norms['normalization'],1e-9)
    except ValueError: failed=True
    if not failed: raise ValueError('normalization negative gate failed')
    return dict(N=N,g=metadata['g'],source_run_sha=metadata['source_run_sha'],source_count=len(source),target_count=len(target),K2_channels_rebuilt=channels,projected_couplings_rebuilt=ncon,max_amplitude_difference=maxerr,input_sha={str(p.relative_to(root)):sha(p) for p in root.rglob('*.csv')},status='actual_archived_lowN_action_and_projection_replay_pass')

def odd_gate(root):
    root=Path(root);p=root/'evidence/n5_exchange_vs_flavorX_with_J.csv';rr=rows(p)
    roles={'vacuum':1,'phi11':-1,'T_F':-1,'J11':-1}
    if {r['role'] for r in rr}!=set(roles): raise ValueError('oddN role coverage')
    for r in rr:
        close(float(r['E_four_flavor']),float(r['E_two_segment']),1e-10)
        close(float(r['C2_four_flavor']),float(r['C2_two_segment']),1e-10)
        close(float(r['old_X_eigen']),roles[r['role']]*float(r['bare_segment_exchange_eigen']),1e-10)
    q=root/'evidence/odd_n5_parity_matrix_gate.csv';r=rows(q)[0]
    for name in ('ZF','ZG','FGF','GGG'): close(float(r[name+'_segment']),float(r[name+'_Fock']),1e-10)
    for N in (4,6):
        r=rows(root/f'lowN_half_N{N}.csv')[0]
        close(float(r['f_phi_phi_J']),math.sqrt(3)*abs(float(r['amp_phi_to_J_rank1']))/float(r['density_normalization_R2_1']),1e-12)
        close(float(r['f_phi_phi_T']),math.sqrt(2)*abs(float(r['amp_T_to_phi_rank0']))/float(r['density_normalization_R2_1']),1e-12)
        close(float(r['f_phi_phi_J']),float(r['legacy_J']),1e-10);close(float(r['f_phi_phi_T']),float(r['legacy_T']),1e-10)
    return dict(status='actual_N5_four_flavor_vs_segment_role_and_matrix_replay_pass',role_map=roles,scope='listed states only; no global parity mapping',oracle_sha=sha(p),matrix_oracle_sha=sha(q),N4_N6_current_tensor_regressions='pass')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--low-n-root',required=True);ap.add_argument('--odd-evidence',required=True);ap.add_argument('--output',required=True);a=ap.parse_args()
    result=dict(lowN=[replay(Path(a.low_n_root)/f'N{n}') for n in (4,6)],oddN=odd_gate(a.odd_evidence),verifier_sha=sha(__file__),fresh_many_body_computation=False)
    p=Path(a.output)
    if p.exists(): raise ValueError('preserve previous verifier evidence')
    p.write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps({**result,'lowN':[{k:v for k,v in r.items() if k!='input_sha'} for r in result['lowN']]},indent=2))
