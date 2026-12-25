"""Reproducible, small-matrix analysis of Job 3285. Source files are read-only.
Run with the bundled Python. No eigenvector deserialization or cluster submission.
"""
from pathlib import Path
import csv, hashlib, json, math, re, tomllib
from collections import Counter, defaultdict
import numpy as np

BASE = Path(__file__).resolve().parent
SRC = BASE / 'source/results'
OUT = BASE / 'tables'
OUT.mkdir(exist_ok=True)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    with Path(p).open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def toml(p): return tomllib.loads(Path(p).read_text(encoding='utf-8-sig'))
def write(name, rows):
    if not rows: return
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with (OUT / (name + '.csv')).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
def clean(v):
    if isinstance(v, (np.integer, np.floating)): v = v.item()
    if isinstance(v, float) and not math.isfinite(v): return None
    if isinstance(v, dict): return {k:clean(x) for k,x in v.items()}
    if isinstance(v, (list, tuple)): return [clean(x) for x in v]
    return v
def matrix(p, shape=None):
    rows = read(p)
    if shape is None: shape = (max((int(r['row']) for r in rows),default=0),max((int(r['column']) for r in rows),default=0))
    a = np.zeros(shape); seen = set()
    for r in rows:
        ij = int(r['row'])-1, int(r['column'])-1
        assert ij not in seen and 0 <= ij[0] < shape[0] and 0 <= ij[1] < shape[1]
        assert abs(float(r['imag'])) < 1e-12
        seen.add(ij); a[ij] = float(r['real'])
    assert len(seen) == shape[0]*shape[1] and np.isfinite(a).all(), p
    return a

cal = toml(SRC/'full_post/calibration.toml')
e0 = cal['vacuum_energy']; alpha = cal['alpha_current']; coeff = np.array(cal['coefficients'])
delta = lambda e: alpha*(float(e)-e0)
audit = toml(SRC/'window_audit/window_audit.toml')
extproof = json.loads((SRC/'extended_ope/independent_verification.json').read_text())
mainproof = json.loads((SRC/'main_independent_audit.json').read_text())
resource = json.loads((BASE/'source/finalsummary.json').read_text())
assert resource['exit_code'] == resource['wrapper_exit_code'] == 0
assert extproof['status'] == 'passed_independent_extended_matrix_replay'
assert mainproof['status'] == 'numerical_pass_finite_window_not_CFT'
assert cal['N'] == audit['N'] == extproof['N'] == mainproof['N'] == 12
assert cal['g'] == audit['g'] == extproof['g'] == mainproof['g'] == 1.0092383457693275
assert cal['source_run_sha'] == audit['run_sha256'] == extproof['source_run_sha'] == mainproof['source_run_sha']
checks = []
def check(name, err, tol):
    assert err <= tol, (name, err, tol)
    checks.append(dict(check=name, error=float(err), tolerance=float(tol), status='passed'))
for name, digest in extproof['artifact_sha256'].items():
    check('extended_SHA:'+name, 0 if sha(SRC/'extended_ope'/name)==digest else 1, 0)
for name, digest in extproof['legacy_reference_sha256'].items():
    check('legacy_SHA:'+name, 0 if sha(SRC/'full_post'/name)==digest else 1, 0)
check('raw_spectrum_SHA',0 if sha(SRC/'window_audit/raw_states.csv')==audit['raw_states_sha256'] else 1,0)
check('coverage_SHA',0 if sha(SRC/'window_audit/angular_coverage.csv')==audit['angular_coverage_sha256'] else 1,0)
local_main_hashes=0
for name, digest in mainproof.get('input_sha256',{}).items():
    marker='/results/'
    if marker in name:
        local = SRC / name.split(marker,1)[1]
        if local.is_file():
            check('main_SHA:'+name.split(marker,1)[1],0 if sha(local)==digest else 1,0);local_main_hashes+=1

def irrep(c):
    types=[]
    for x in range(math.ceil(2*math.sqrt(2*max(c,0)))+3):
        l1=x/2
        for y in range(x%2,x+1,2):
            l2=y/2
            if abs((l1*(l1+3)+l2*(l2+1))/2-c)<1e-8:
                a=(x-y)//2; b=y; dim=(a+1)*(b+1)*(a+b+2)*(2*a+b+3)//6
                types.append(f'B2[{a},{b}] dim={dim}')
    return '; '.join(types), 'unique_Casimir_irrep_type' if len(types)==1 else 'ambiguous_or_unknown'

coverage=defaultdict(list)
for r in read(SRC/'window_audit/angular_coverage.csv'):
    coverage[(r['source_block'],int(r['original_index']))].append(r)
states=[]; bykey={}; bycoord={}; casrank=Counter()
for r in read(SRC/'window_audit/raw_states.csv'):
    block=r['block']; idx=int(r['original_index']); L=int(block.split('_L')[1]); cas=round(float(r['C2']))
    type_name,type_status=irrep(cas); cov=coverage[(block,idx)]; casrank[(block,cas)]+=1
    st=dict(block=block,L=L,original_index=idx,C2=cas,irrep_type=type_name,irrep_status=type_status,
        same_C2_energy_rank=casrank[(block,cas)],energy=float(r['energy']),Delta=delta(r['energy']),
        H_residual=float(r['H_residual']),C2_residual=float(r['C2_residual']),state_norm=float(r['state_norm']),
        lowering_window_status=('not_audited_for_this_source_L' if not cov else
          'complete_saved_lowering_window' if all(t['coverage_status']=='complete_saved_lowering_window' for t in cov) else 'unresolved_target_energy_frontier'),
        guarded_frontier=min((float(t['guarded_target_frontier']) for t in cov),default=None),
        raw_K2=None,kk_source_scope='not_computed_for_this_state',physical_parity='unresolved',
        identity_status='raw_energy_state_unassigned',state_key=r['eigenpayload_sha256']+':'+str(idx),
        eigenpayload_sha256=r['eigenpayload_sha256'],run_sha256=audit['run_sha256'])
    states.append(st);bykey[st['state_key']]=st;bycoord[(block,idx)]=st
assert len(states)==len(bykey)==291

def loadedge(folder, sourceblock, targetblock):
    ident=toml(folder/'identity.toml'); ss=read(folder/'source_states.csv'); tt=read(folder/'target_states.csv')
    si=ident['source_selected_indices'];ti=ident['target_selected_indices']
    for side,rr,ids,block in [('source',ss,si,sourceblock),('target',tt,ti,targetblock)]:
        for j,(r,idx) in enumerate(zip(rr,ids)):
            st=bycoord[(block,idx)];assert st['eigenpayload_sha256']==ident[side+'_sha']
            check(folder.relative_to(SRC).as_posix()+f':{side}_energy_{idx}',abs(float(r['energy'])-st['energy']),1e-10)
            assert round(float(r['C2']))==st['C2']
    ms=[matrix(p,(len(tt),len(ss))) for p in sorted(folder.glob('candidate*.csv'))]
    a=sum(c*m for c,m in zip(coeff,ms)) if len(ms)==2 else ms[0]
    se=np.array([float(r['energy']) for r in ss]);te=np.array([float(r['energy']) for r in tt]);sc=np.array([round(float(r['C2'])) for r in ss]);tc=np.array([round(float(r['C2'])) for r in tt])
    tol=max(1e-8,10*(ident['source_max_h']+ident['target_max_h']))
    return dict(folder=folder,ident=ident,sourceblock=sourceblock,targetblock=targetblock,si=si,ti=ti,
      se=se,te=te,sc=sc,tc=tc,a=a,ms=ms,tol=tol,k=a*((te[:,None]<se[None,:]-tol)&(tc[:,None]==sc[None,:])))

edges=[]
forward=loadedge(SRC/'extended_ope/exports/kk_L0_L1','s0_s0_L0','s0_s0_L1');edges.append(forward)
reverse=loadedge(SRC/'extended_ope/exports/kk_L1_L0','s0_s0_L1','s0_s0_L0')
check('full_window_KK_reverse_signed',np.linalg.norm(reverse['a']+math.sqrt(3)*forward['a'].T),1e-7)
for L in (1,2):
    for Lt in (L-1,L,L+1):edges.append(loadedge(SRC/f'full_post/exports/kk_L{L}_L{Lt}',f's0_s0_L{L}',f's0_s0_L{Lt}'))
for Lt in (0,1,2):edges.append(loadedge(SRC/f'current_kk/exports/L1_to_L{Lt}','s0_s1_L1',f's0_s1_L{Lt}'))

groups=defaultdict(list)
for edge in edges:groups[edge['sourceblock']].append(edge)
lowerlinks=[];raw_k2={};capture_diagnostics=[]
for block,ee in groups.items():
    for j,idx in enumerate(ee[0]['si']):
        value=0.
        for ed in ee:
            assert ed['si']==ee[0]['si']; L=int(block.split('_L')[1]);Lt=int(ed['targetblock'].split('_L')[1]);weight=(2*Lt+1)/(2*L+1)
            value+=weight*float(np.sum(ed['k'][:,j]**2))
            gram=np.zeros((2,2))
            for g in read(ed['folder']/'image_gram.csv'):
                if int(g['source_index'])==j+1:gram[int(g.get('candidate_p',g.get('p')))-1,int(g.get('candidate_q',g.get('q')))-1]=float(g['value'])
            fullnorm=float(coeff@gram@coeff); captured=float(np.sum(ed['a'][:,j]**2))
            check(f'capture_bound:{block}:{idx}:L{Lt}',max(0,captured-fullnorm),1e-7*max(1,fullnorm))
            capture_diagnostics.append(dict(source_block=block,source_index=idx,target_L=Lt,full_image_norm2=fullnorm,
                captured_image_norm2=captured,capture_fraction=captured/fullnorm if fullnorm>1e-12 else None,
                missing_image_norm2=max(0,fullnorm-captured),scope='all_saved_same_C2_targets_both_lowering_and_raising'))
            for i,tidx in enumerate(ed['ti']):
                if ed['tc'][i]==ed['sc'][j] and ed['te'][i]<ed['se'][j]-ed['tol']:
                    lowerlinks.append(dict(source_block=block,source_index=idx,target_block=ed['targetblock'],target_index=tidx,C2=int(ed['sc'][j]),
                       source_Delta=delta(ed['se'][j]),target_Delta=delta(ed['te'][i]),Delta_gap=alpha*(ed['se'][j]-ed['te'][i]),
                       signed_amplitude=float(ed['a'][i,j]),angular_weight=weight,weighted_norm2=weight*float(ed['a'][i,j]**2),
                       source_key=bycoord[(block,idx)]['state_key'],target_key=bycoord[(ed['targetblock'],tidx)]['state_key'],
                       interpretation='finite_window_lowering_link_not_unique_descendant_assignment'))
        st=bycoord[(block,idx)];st['raw_K2']=value;st['kk_source_scope']='full_saved_L0' if block=='s0_s0_L0' else 'original_prefix10'
        st['identity_status']='low_K_energy_state_candidate' if value<=.25 else 'appreciable_lowering_descendant_evidence'
        if st['lowering_window_status']!='complete_saved_lowering_window':st['identity_status']='unresolved_KK_due_to_target_window'
        raw_k2[(block,idx)]=value

def dominant(Q,ids,j):
    k=int(np.argmax(abs(Q[:,j]))); return ids[k],float(Q[k,j]**2)

projected=[];mixing=[];rankdiag=[];normratios=[]
for thresh in (.05,.1,.25,.5):
    folder=SRC/f'extended_ope/projections/threshold_{thresh}'
    fullstates=read(folder/'states_full.csv');Qfull=matrix(folder/'Q_full.csv',(43,len(fullstates)));n=toml(folder/'normalization.toml')
    M=matrix(SRC/'extended_ope/exports/gamma2_L0_L0/candidate1.csv',(43,43));qmq=matrix(folder/'QGammaQ.csv',(len(fullstates),len(fullstates)))
    check(f'QGammaQ_t{thresh}',np.max(abs(Qfull.T@M@Qfull-qmq)),1e-9)
    normratios.append(dict(threshold=thresh,normalization=n['normalization'],raw_normalization=n['raw_normalization'],relative_shift=n['normalization']/n['raw_normalization']-1))
    for cas in (0,2,5):
        d=folder/f'C2_{cas}';iden=toml(d/'identity.toml');ids=iden['source_original_indices'];guard=toml(d/'guard.toml');ti=guard['target_original_indices']
        Q=matrix(d/'Q.csv',(len(ids),len(read(d/'states.csv'))));K2=matrix(d/'K2.csv',(len(ids),len(ids)))
        ix=[forward['si'].index(i) for i in ids];tx=[forward['ti'].index(i) for i in ti]
        K=forward['k'][np.ix_(tx,ix)];check(f'K2_rebuild_t{thresh}_C2{cas}',np.max(abs(K2-3*K.T@K)),1e-7)
        lambdas=np.linalg.eigvalsh(K2);vals=np.array([float(r['K2']) for r in read(d/'k2_values.csv')])
        check(f'eigenspectrum_t{thresh}_C2{cas}',np.max(abs(lambdas-vals)),1e-7)
        check(f'Q_orthonormal_t{thresh}_C2{cas}',np.linalg.norm(Q.T@Q-np.eye(Q.shape[1])),1e-9)
        E=np.array([bycoord[('s0_s0_L0',i)]['energy'] for i in ids]);ss=read(d/'states.csv')
        rankdiag.append(dict(threshold=thresh,C2=cas,n_source=len(ids),n_target=len(ti),lowering_matrix_rank=int(np.linalg.matrix_rank(K,tol=1e-7)),
           rank_deficiency_nullity=len(ids)-int(np.linalg.matrix_rank(K,tol=1e-7)),rank_absolute_tolerance=1e-7,n_lowK_modes=Q.shape[1],
           excluded_indices=';'.join(map(str,iden['excluded_original_indices'])),minimum_excluded_Delta=min((bycoord[('s0_s0_L0',i)]['Delta'] for i in iden['excluded_original_indices']),default=None)))
        fullcas=[(j,r) for j,r in enumerate(fullstates) if int(r['C2'])==cas]
        for j,r in enumerate(ss):
            energy=float(r['energy']);res=float(r['energy_mixing_residual']);k=float(Q[:,j]@K2@Q[:,j]);dom,purity=dominant(Q,ids,j)
            check(f'projected_energy_t{thresh}_C2{cas}_{j+1}',abs(float(Q[:,j]@(E*Q[:,j]))-energy),1e-9)
            check(f'projected_residual_t{thresh}_C2{cas}_{j+1}',abs(float(np.linalg.norm((E-energy)*Q[:,j]))-res),1e-9)
            key=fullcas[j][1]['state_key'];type_name,type_status=irrep(cas)
            projected.append(dict(scope='extended_full_scalar',threshold=thresh,L=0,C2=cas,projected_mode=j+1,state_key=key,energy=energy,Delta=delta(energy),
               energy_mixing_residual=res,Delta_mixing_residual=alpha*res,K2_expectation=k,dominant_raw_index=dom,dominant_weight=purity,
               irrep_type=type_name,energy_quality='sigma_E_le_0.05' if res<=.05 else 'sigma_E_gt_0.05',
               identity_status='finite_window_lowK_candidate_unassigned',physical_parity='unresolved'))
            for i,idx in enumerate(ids):mixing.append(dict(scope='extended_full_scalar',threshold=thresh,L=0,C2=cas,projected_mode=j+1,projected_key=key,
                raw_index=idx,coefficient=float(Q[i,j]),weight=float(Q[i,j]**2),raw_key=bycoord[('s0_s0_L0',idx)]['state_key']))

for scope,folder,block,L in [('main_prefix10',SRC/'full_post/exports','s0_s0_L0',0),('main_prefix10',SRC/'full_post/exports','s0_s0_L1',1),('main_prefix10',SRC/'full_post/exports','s0_s0_L2',2),('current_prefix10',SRC/'current_kk/exports','s0_s1_L1',1)]:
    paths=sorted(folder.glob(f'projection_L{L}_C2_*')) if scope=='main_prefix10' else sorted(folder.glob('C2_*'))
    for d in paths:
        st=toml(d/'status.toml');ids=st['source_indices'];cas=int(st['C2'])
        if not (d/'Q.csv').exists():continue
        kv=read(d/'k2_values.csv');nkeep=sum(float(r['K2'])<=.25 for r in kv)
        Q=matrix(d/'Q.csv',(len(ids),nkeep));K2=matrix(d/'K2.csv',(len(ids),len(ids)))
        assert Q.shape[0]==len(ids)
        E=np.array([bycoord[(block,i)]['energy'] for i in ids]);rebuilt=np.zeros_like(K2)
        for ed in groups[block]:
            jx=[ed['si'].index(i) for i in ids];tx=np.flatnonzero(ed['tc']==cas);K=ed['k'][np.ix_(tx,jx)];Lt=int(ed['targetblock'].split('_L')[1]);rebuilt+=(2*Lt+1)/(2*L+1)*(K.T@K)
        check(f'{scope}_L{L}_C2{cas}_K2',np.max(abs(K2-rebuilt),initial=0),1e-7)
        for j in range(Q.shape[1]):
            en=float(Q[:,j]@(E*Q[:,j]));res=float(np.linalg.norm((E-en)*Q[:,j]));dom,purity=dominant(Q,ids,j);key=f'{scope}_L{L}_C2{cas}_mode{j+1}'
            projected.append(dict(scope=scope,threshold=.25,L=L,C2=cas,projected_mode=j+1,state_key=key,energy=en,Delta=delta(en),energy_mixing_residual=res,
               Delta_mixing_residual=alpha*res,K2_expectation=float(Q[:,j]@K2@Q[:,j]),dominant_raw_index=dom,dominant_weight=purity,irrep_type=irrep(cas)[0],
               energy_quality='sigma_E_le_0.05' if res<=.05 else 'sigma_E_gt_0.05',identity_status='finite_window_lowK_candidate_unassigned',physical_parity='unresolved'))
            for i,idx in enumerate(ids):mixing.append(dict(scope=scope,threshold=.25,L=L,C2=cas,projected_mode=j+1,projected_key=key,raw_index=idx,
               coefficient=float(Q[i,j]),weight=float(Q[i,j]**2),raw_key=bycoord[(block,idx)]['state_key']))

norm=toml(SRC/'full_post/normalization.toml')['density_normalization']
M=matrix(SRC/'extended_ope/exports/gamma2_L0_L0/candidate1.csv',(43,43))
check('Gamma0_Hermiticity',np.linalg.norm(M-M.T),1e-10)
check('phi_vacuum_normalization',abs(abs(M[1,0])-norm),1e-10)
opes=[]
for r in read(SRC/'extended_ope/phi_phi_scalar_tower.csv'):
    cas=int(r['C2']);ctx=r['context'];st=bykey.get(r['state_key']);pr=next((p for p in projected if p['state_key']==r['state_key']),None)
    if ctx=='raw_full_saved':
        assert st is not None; idx=st['original_index']; amp=M[1,idx-1]
        check('raw_OPE_replay:'+r['state_key'],abs(float(r['finite_N_magnitude'])-float(r['factor'])*abs(amp)/norm),1e-10)
    else:
        d=SRC/'extended_ope/projections'/ctx.replace('KK_','');ss=read(d/'states_full.csv');qmq=matrix(d/'QGammaQ.csv',(len(ss),len(ss)))
        ni=toml(d/'normalization.toml');pi=next(j for j,s in enumerate(ss) if s['state_key']==ni['phi_state_key']);oi=next(j for j,s in enumerate(ss) if s['state_key']==r['state_key'])
        check('projected_OPE_signed:'+r['state_key'],abs(float(r['signed_amplitude_stored_gauge'])-qmq[pi,oi]),1e-10)
        check('projected_OPE_ratio:'+r['state_key'],abs(float(r['finite_N_magnitude'])-float(r['factor'])*abs(qmq[pi,oi])/ni['normalization']),1e-10)
    opes.append(dict(context=ctx,L=0,C2=cas,channel_family='phi_phi_singlet' if cas==0 else 'phi_phi_T14',state_key=r['state_key'],
      original_index=st['original_index'] if st else None,projected_mode=pr['projected_mode'] if pr else None,energy=float(r['energy']),Delta=delta(r['energy']),
      signed_amplitude_stored_gauge=float(r['signed_amplitude_stored_gauge']),normalization=float(r['normalization']),factor=float(r['factor']),
      finite_N_magnitude=float(r['finite_N_magnitude']),energy_mixing_residual=float(r['energy_mixing_residual']),
      K2_expectation=float(r['K2_expectation']) if r['K2_expectation']!='NaN' else (st['raw_K2'] if st else None),
      dominant_raw_index=pr['dominant_raw_index'] if pr else (st['original_index'] if st else None),
      lowering_window_status=st['lowering_window_status'] if st else 'guarded_projected_source',
      numerical_amplitude_status='nonzero_above_1e-8' if float(r['finite_N_magnitude'])>1e-8 else 'numerically_small_not_exact_selection_rule',
      identity_status='finite_N_magnitude_primary_and_parity_unassigned'))
for r in read(SRC/'extended_ope/phi_phi_spin2_singlet_tower_raw.csv'):
    st=bykey[r['state_key']]; assert st['L']==2 and st['C2']==0
    check('rank2_reverse:'+r['state_key'],abs(float(r['signed_amplitude'])-float(r['reverse_div_sqrt5'])),1e-10)
    opes.append(dict(context='raw_spin2_saved',L=2,C2=0,channel_family='phi_phi_spin2_singlet',state_key=r['state_key'],original_index=st['original_index'],
      projected_mode=None,energy=st['energy'],Delta=st['Delta'],signed_amplitude_stored_gauge=float(r['signed_amplitude']),normalization=float(r['normalization']),
      factor=float(r['factor']),finite_N_magnitude=float(r['finite_N_magnitude']),energy_mixing_residual=0.,K2_expectation=st['raw_K2'],dominant_raw_index=st['original_index'],
      lowering_window_status=st['lowering_window_status'],numerical_amplitude_status='nonzero_above_1e-8' if float(r['finite_N_magnitude'])>1e-8 else 'numerically_small_not_exact_selection_rule',
      identity_status='raw_spin2_higher_primary_unassigned'))

matrix_elements=[]
for i in range(43):
    for j in range(43):
        bra=bycoord[('s0_s0_L0',i+1)];ket=bycoord[('s0_s0_L0',j+1)]
        matrix_elements.append(dict(context='raw_full_scalar',operator='Gamma2_rank0',bra_key=bra['state_key'],ket_key=ket['state_key'],
            bra_C2=bra['C2'],ket_C2=ket['C2'],bra_Delta=bra['Delta'],ket_Delta=ket['Delta'],signed_amplitude=float(M[i,j]),normalization=norm,
            amplitude_over_phi_normalization=float(M[i,j]/norm),CFT_CG_factor=None,identity_status='matrix_element_mixed_external_OPE_not_normalized'))
for thresh in (.05,.1,.25,.5):
    d=SRC/f'extended_ope/projections/threshold_{thresh}';ss=read(d/'states_full.csv');A=matrix(d/'QGammaQ.csv',(len(ss),len(ss)));n=toml(d/'normalization.toml')['normalization']
    for i,bra in enumerate(ss):
        for j,ket in enumerate(ss):
            matrix_elements.append(dict(context=f'KK_threshold_{thresh}',operator='Gamma2_rank0',bra_key=bra['state_key'],ket_key=ket['state_key'],bra_C2=int(bra['C2']),ket_C2=int(ket['C2']),
              bra_Delta=delta(bra['energy']),ket_Delta=delta(ket['energy']),signed_amplitude=float(A[i,j]),normalization=n,amplitude_over_phi_normalization=float(A[i,j]/n),
              CFT_CG_factor=None,identity_status='projected_matrix_element_mixed_external_OPE_not_normalized'))

for r in read(SRC/'extended_ope/rank2_phi_full_target_amplitudes.csv'):
    st=bycoord[('s0_s0_L2',int(r['target_original_index']))]
    matrix_elements.append(dict(context='raw_full_spin2_target',operator='Gamma2_rank2_phi_source',bra_key=st['state_key'],ket_key=bycoord[('s0_s0_L0',2)]['state_key'],bra_C2=st['C2'],ket_C2=2,
      bra_Delta=st['Delta'],ket_Delta=bycoord[('s0_s0_L0',2)]['Delta'],signed_amplitude=float(r['amplitude']),normalization=norm,amplitude_over_phi_normalization=float(r['amplitude'])/norm,
      CFT_CG_factor=math.sqrt(15/8) if st['C2']==0 else None,identity_status='rank2_full_target_amplitudes_CG_only_available_for_singlet'))

leading=[]
for name in ('raw','projected_scalar_raw_spin2','projected_all'):
    for r in read(SRC/f'full_post/ope_{name}.csv'):
        leading.append(dict(evidence=name,channel=r['channel'],source_state=r['source_state'],target_state=r['target_state'],
           source_Delta=delta(r['source_energy']),target_Delta=delta(r['target_energy']),finite_N_estimate=float(r['finite_N_estimate']),
           signed_amplitude=float(r['signed_amplitude_arbitrary_state_phase']),source_energy_residual=float(r['source_energy_mixing_residual']),target_energy_residual=float(r['target_energy_mixing_residual']),status=r['status']))

stability=[]
for cas in (0,2,5):
    pp=[p for p in projected if p['scope']=='extended_full_scalar' and p['C2']==cas]
    for mode in sorted({p['projected_mode'] for p in pp}):
        rr=[p for p in pp if p['projected_mode']==mode];oo=[o for o in opes if o['context'].startswith('KK_threshold') and o['C2']==cas and o['projected_mode']==mode]
        stability.append(dict(C2=cas,projected_mode=mode,n_thresholds=len(rr),Delta_min=min(p['Delta'] for p in rr),Delta_max=max(p['Delta'] for p in rr),
            Delta_spread=max(p['Delta'] for p in rr)-min(p['Delta'] for p in rr),sigma_E_max=max(p['energy_mixing_residual'] for p in rr),
            magnitude_min=min((o['finite_N_magnitude'] for o in oo),default=None),magnitude_max=max((o['finite_N_magnitude'] for o in oo),default=None),
            dominant_indices=';'.join(map(str,sorted({p['dominant_raw_index'] for p in rr}))),
            comparison_scope='same_mode_energy_order_within_same_C2_and_fixed_source_window_not_cross_N_identity'))

# Coincident energies are a diagnostic for symmetry copies, never an automatic state join.
coincidences=[]
for a in states:
    for b in states:
        if a['block']=='s0_s0_L'+str(a['L']) and b['block']=='s0_s1_L'+str(a['L']) and a['C2']==b['C2'] and abs(a['energy']-b['energy'])<1e-7:
            coincidences.append(dict(L=a['L'],C2=a['C2'],main_index=a['original_index'],other_index=b['original_index'],Delta=a['Delta'],energy_difference=abs(a['energy']-b['energy']),main_key=a['state_key'],other_key=b['state_key'],status='possible_symmetry_copy_no_wavefunction_intertwiner_proof'))

blocksummary=[]
for block,meta in audit['blocks'].items():
    rr=[s for s in states if s['block']==block]
    blocksummary.append(dict(block=block,saved_states=len(rr),Hilbert_block_dimension=meta['dimension'],Delta_min=min(s['Delta'] for s in rr),Delta_max=max(s['Delta'] for s in rr),
       complete_lowering_window=sum(s['lowering_window_status']=='complete_saved_lowering_window' for s in rr),unresolved_lowering_window=sum(s['lowering_window_status']=='unresolved_target_energy_frontier' for s in rr),
       KK_sources_computed=sum(s['raw_K2'] is not None for s in rr),max_H_residual=max(s['H_residual'] for s in rr),max_C2_residual=max(s['C2_residual'] for s in rr)))
manifest=[dict(relative_path=p.relative_to(BASE/'source').as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted((BASE/'source').rglob('*')) if p.is_file()]
for name,rows in [('spectrum_all',states),('block_summary',blocksummary),('KK_projected_states',projected),('KK_mixing_coefficients',mixing),('KK_rank_and_window',rankdiag),('KK_threshold_stability',stability),('KK_lowering_links',lowerlinks),('KK_capture_diagnostics',capture_diagnostics),('OPE_towers',opes),('OPE_leading',leading),('OPE_matrix_elements',matrix_elements),('normalization_stability',normratios),('possible_symmetry_copies',coincidences),('local_verification',checks),('source_manifest',manifest)]:write(name,clean(rows))

raw_tower=[o for o in opes if o['context'].startswith('raw') and o['Delta']>1e-8]
summary=dict(N=12,g=cal['g'],job_id=3285,run_sha256=audit['run_sha256'],saved_states=len(states),blocks=blocksummary,
   projected_extended_modes_per_threshold=Counter(p['threshold'] for p in projected if p['scope']=='extended_full_scalar'),
   local_verification_checks=len(checks),main_result_hashes_checked=local_main_hashes,raw_nonvacuum_OPE_rows=len(raw_tower),
   raw_nonzero_OPE_rows=sum(o['finite_N_magnitude']>1e-8 for o in raw_tower),matrix_element_rows=len(matrix_elements),
   maximum_H_residual=max(s['H_residual'] for s in states),maximum_C2_residual=max(s['C2_residual'] for s in states),
   leading_OPE=extproof['leading_OPE_regression'],alpha_current=alpha,vacuum_energy=e0,calibration=cal,
   lowK_rank_diagnostics=rankdiag,normalization_stability=normratios,threshold_stability=stability,
   rank2_capture_fraction=toml(SRC/'extended_ope/rank2_identity.toml')['capture_norm2']/toml(SRC/'extended_ope/rank2_identity.toml')['full_image_norm2'],
   completed_UTC=resource['finished_timestamp'],elapsed_hours=resource['child_wall_seconds']/3600,
   average_CPU_percent=resource['average_percent_of_allocated_physical_cores'],Slurm_peak_GiB=resource['slurm_maximum_task_rss_bytes']/2**30,
   sampled_RSS_peak_GiB=resource['peak_sampled_aggregate_rss_bytes']/2**30,
   limitations=['291 saved block states; not full Hilbert spectrum or deduplicated SO5 multiplets',
     'Only full saved L0 scalar source window extended; main L1/L2 and current source KK use original prefix10',
     'K2 and sigma_E are finite-window diagnostics; physical parity and CFT primary identities unresolved',
     'Signed matrix elements use saved gauge; physical OPE signs require coherent external-state phase convention',
     'Mixed higher vector OPE stored as matrices; CG/channel normalization not supplied',
     'Source eigenvector SHA receipts were checked on cluster, not independently rehashed locally; large wavefunctions not downloaded',
     'No N extrapolation or new eigensolve in this analysis'])
(BASE/'summary.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2),encoding='utf-8')

def mdtable(rows,cols):
    def fmt(v):
        if v is None:return '—'
        if isinstance(v,float):return f'{v:.8g}'
        return str(v).replace('|','/').replace('\n',' ')
    return '| '+' | '.join(label for key,label in cols)+' |\n| '+' | '.join('---' for _ in cols)+' |\n'+'\n'.join('| '+' | '.join(fmt(r.get(k)) for k,label in cols)+' |' for r in rows)
selected=[o for o in opes if o['context']=='KK_threshold_0.25']
report=['# N=12 Job 3285 谱学与 OPE 分析','',
  f'模型：Zhou v0.0.5，N=12，g={cal["g"]}，R²=12。任务于北京时间 2026-10-12 13:54:47 完成，退出码 0，耗时 {summary["elapsed_hours"]:.3f} 小时。',
  '本报告处理本次保存窗口中的全部 291 个块内能量态以及已计算的 KK/OPE 结果。它们不是全 Hilbert 空间，也不是已去重的 291 个 SO(5) 多重态。',
  '', '## 主要结果', '',
  f'- 谱数值质量：最大 H 残差 {summary["maximum_H_residual"]:.3g}，最大 C2 残差 {summary["maximum_C2_residual"]:.3g}。',
  f'- 本地执行 {len(checks)} 项来源、态索引、小矩阵重建、投影及 OPE 复核，全部通过；远端主验收 {mainproof["checks"]} 项通过。',
  '- 扩展标量窗口中，每个阈值保留 13 个低 K 模式：singlet 5 个（含真空）、vector 4 个、T14 4 个。',
  f'- 原始非真空 phi×phi 幅度比共 {len(raw_tower)} 条，其中 {summary["raw_nonzero_OPE_rows"]} 条大于 1e-8；其余保留为数值小量，未判为精确选择定则零。',
  '- 阈值 0.05/0.1/0.25/0.5 下得到相同保留维数和几乎相同能量，但这不等于目标能窗或跨 N 稳定性。',
  '', '## 谱的覆盖', '', mdtable(blocksummary,[('block','块'),('saved_states','保存态'),('Delta_max','最高 Δ'),('KK_sources_computed','已计算 KK 源态'),('complete_lowering_window','完整下降窗'),('unresolved_lowering_window','下降窗不足')]),
  '', '完整下降窗列仅覆盖审计过的 L；未审计的 L3 和 (0,1) L0/L2 不作为零覆盖判定。主扇区 L1/L2 和 current 的原始 KK 只计算前 10 个源态，其目标使用更深保存窗。L0 完整窗口的扩展投影针对 C2=0、2、5。',
  '', '## 标定、表示和态身份', '',
  f'使用 Δ=α(E−E₀)，E₀={e0:.15g}，α={alpha:.15g}，current 的 Δ=2 是标定条件。stress 候选 Δ={delta(18.96458865409581):.9f}；其接近 3 与所用调耦合点有关，不能当作独立的 CFT 证明。',
  f'生成元系数为 {coeff.tolist()}，真空泄漏为 {cal["vacuum_leakage"]:.6g}。S 到标定 L1 后裔的 Δ 间隔相对 1 偏差为 {cal["descendant_gap_error"]:.6g}，应保留为有限 N 误差。',
  'SO(5) 表示按生产代码的 B2 最高权公式枚举；C2 唯一时只标记表示类型，不能识别同表示的不同副本。跨块近简并另列 possible_symmetry_copies.csv，没有用能量最近邻替换 state_key。真实物理宇称尚未得到。',
  '', '## 完整标量投影候选（K² 阈值 0.25）', '',
  mdtable([p for p in projected if p['scope']=='extended_full_scalar' and p['threshold']==.25],[('C2','C2'),('projected_mode','模式'),('Delta','Δ'),('energy_mixing_residual','σE'),('K2_expectation','⟨K²⟩'),('dominant_raw_index','主导原始 index'),('dominant_weight','主导权重')]),
  '', 'σE≤0.05 是本分析沿用的能量混合诊断阈值，不是理论认证阈值。vector 第二个低 K 模式 σE≈0.0954，第三个≈0.0532；T14 第三个≈0.0677，均未通过此诊断。保留 v/t 模式编号，不直接命名 v′/v″ 或 t′/t″。',
  '完整 singlet 源窗排除了 index 38、39；vector 排除 36、41；T14 排除 34、37、40、42，因为全块 L1 目标能量上限不足。未用缺失的目标矩阵元填零。',
  '', '## OPE 约定及 leading 系数', '',
  f'归一化采用 |⟨phi|Gamma2(rank0)|vac⟩|={norm:.15g}。标量 singlet 因子 1，T14 因子 √5/2，spin-2 singlet 因子 √(15/8)，保持已验生产约定。',
  mdtable([r for r in leading if r['evidence']=='raw'],[('channel','通道'),('finite_N_estimate','有限 N 幅度估计'),('signed_amplitude','保存相位下矩阵元')]),
  '这三个 leading 值与旧谱窗结果完全一致。带符号幅度受保存态的任意相位影响，报告的有限 N OPE 采用绝对值，未赋予物理符号。',
  '', '## 主扇区 L1/L2 与 current 的投影候选', '',
  mdtable([p for p in projected if p['scope']!='extended_full_scalar' and (p['scope']=='current_prefix10' or p['L']!=0)], [('scope','来源'),('L','L'),('C2','C2'),('projected_mode','模式'),('Delta','Δ'),('energy_mixing_residual','σE'),('K2_expectation','⟨K²⟩')]),
  '这些是前 10 源态的投影结果，不能代表高能完整 L1/L2 窗口的 KK 分类。current 的第二个 C2=3 模式 σE≈0.1797，明显混合；原始 current 候选的 Δ=2 由标定固定。',
  '', '## 原始 phi×phi 塔（全部非真空条目）', '',
  mdtable(raw_tower,[('L','L'),('C2','C2'),('original_index','index'),('Delta','Δ'),('finite_N_magnitude','幅度比'),('K2_expectation','原态 K²'),('lowering_window_status','下降窗')]),
  '', '## 投影后的标量 phi×phi 塔（阈值 0.25）', '',
  mdtable(selected,[('C2','C2'),('projected_mode','模式'),('Delta','Δ'),('finite_N_magnitude','幅度比'),('energy_mixing_residual','σE'),('dominant_raw_index','主导 index')]),
  'singlet 的四个非真空低 K 模式中，在 σE≤0.05 且幅度比>1e-8 条件下只有三个非零模式，包含 leading S。Δ≈5.3034 的模式幅度为数值小量。因此当前数据不能宣称已经得到 S 之外三个非零的 s′、s″、s‴ 系数。',
  '', '## 下降链接和有限窗风险', '',
  'KK_lowering_links.csv 包含已计算源态全部同 C2 的严格降能链接及角动量权重。较大下降范数是后裔证据；它不能唯一决定属于哪条 conformal family。K² 的低子空间可能混合不同能量本征态，因此必须同时读 Q 和 σE。',
  mdtable([r for r in rankdiag if r['threshold']==.25],[('C2','C2'),('n_source','源维数'),('n_target','目标维数'),('lowering_matrix_rank','下降矩阵秩'),('rank_deficiency_nullity','零空间维数'),('n_lowK_modes','低 K 模式数')]),
  '有限矩形矩阵的秩不足本身会产生零空间。四个阈值结果不变，可能反映谱隙或共同零空间，不能代替扩大目标窗、改变生成元和跨 N 的判别。',
  f'spin-2 phi 作用在全 L2 保存窗的捕获范数比例为 {summary["rank2_capture_fraction"]:.8%}；该比例针对所有 C2 的保存目标，不等于仅 singlet 塔的捕获率。',
  '', '## 矩阵信息和未覆盖通道', '',
  f'OPE_matrix_elements.csv 保存 {len(matrix_elements)} 条矩阵记录：43×43 原始 rank0 矩阵、四个阈值的 Q†GammaQ，以及 phi 到全部 41 个 L2 目标的 rank2 幅度。',
  'v×s、v×t 等涉及高阶 vector 的信息可从 rank0 矩阵继续收缩。但矩阵元除以 phi 真空响应仍不是相应混合通道的归一化 CFT OPE；CG、外态身份和统一相位尚未验证，因此这类通道只交付矩阵记录。',
  '本次任务没有 singlet/T14 局域插入算符的完整目录，因此 f(v′v′s)、f(ttt′)、SSS/STT/TTT 等不在本次结果中。未将旧波函数相位或投影 index 与本次新谱直接拼接。',
  '', '## 文件与复现', '',
  '报告旁的 tables/ 保存全部 CSV，source/ 保留取回的原始结果，source_manifest.csv 记录逐文件 SHA256。analyze.py 可从该快照重新生成本报告和所有分析表。',
  '本地验证的是已下载结果、小矩阵和来源收据。大型本征波函数未下载，未在本地重新做 H/C2 matvec；这些使用远端通过的谱审计及 payload SHA。',
  f'最终平均 CPU 使用率 {summary["average_CPU_percent"]:.3f}%（96 物理核），Slurm RSS 峰值 {summary["Slurm_peak_GiB"]:.3f} GiB，采样进程树 RSS 峰值 {summary["sampled_RSS_peak_GiB"]:.3f} GiB，未触发内存保护。',
  '下一步若要确认带撇 primary，应优先补足目标能窗和真实宇称、检查高阶 vector 的能量混合，再连接多 N 的同一态证据；本轮没有提交新计算。','']
(BASE/'REPORT.md').write_text('\n'.join('\n'+item+'\n' if item.startswith('| ') else item for item in report),encoding='utf-8')

# Workbook payload keeps numeric types; JSON contains all analysis rows, no rounded strings.
payload=dict(summary=clean(summary),tables=clean(dict(spectrum=states,blocks=blocksummary,projected=projected,mixing=mixing,rank=rankdiag,stability=stability,
    lowering=lowerlinks,capture=capture_diagnostics,ope=opes,leading=leading,matrices=matrix_elements,normalization=normratios,copies=coincidences,checks=checks)),metadata=dict(E0=e0,alpha=alpha,density_norm=norm))
(BASE/'workbook_data.json').write_text(json.dumps(payload,ensure_ascii=False,allow_nan=False),encoding='utf-8')
print(json.dumps(clean(dict(saved=len(states),checks=len(checks),raw_OPE_rows=len(raw_tower),nonzero=sum(o['finite_N_magnitude']>1e-8 for o in raw_tower),matrix_elements=len(matrix_elements),report=str(BASE/'REPORT.md'))),ensure_ascii=False,indent=2))
