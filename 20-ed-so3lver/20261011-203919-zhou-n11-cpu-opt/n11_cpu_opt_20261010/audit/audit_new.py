"""Independent replay of new all-angular KK results in original frozen gauges.

The Julia adapter exports small data. This verifier compares source identities to
the independent historical audit, checks fresh-target provenance/diagnostics,
and reconstructs all K2 matrices and mixed states without production imports.
"""
from __future__ import annotations
import argparse,hashlib,json,math,tomllib
from pathlib import Path
import numpy as np
from audit_v1 import RUN_SHA,BASIS_SHA,PAIRS,PINS,need,near,clean,save_json,save_csv,solve_projection,check_gram

PACKAGE='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
LEGACY_COEFF=np.array([-755.7433015281274,742.0870816175697])
THRESHOLDS=(.05,.1,.25,.5)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def matrix(d,k,shape=None):
    x=np.asarray(d[k],float)
    if shape is not None and x.size==0:x=x.reshape(shape)
    need(np.isfinite(x).all(),'Nonfinite '+k);return x
def finite_float(x):return float(x)
def fit_gram(G,cal,target):
    vals,U=np.linalg.eigh(G);vals=np.maximum(vals,0);G=U@np.diag(vals)@U.T
    null=vals<=1e-11*max(max(abs(vals)),np.finfo(float).eps)
    if null.any() and np.linalg.norm(U[:,null].T@cal)>1e-11*max(np.linalg.norm(cal),1):q=U[:,null]@(U[:,null].T@cal)
    else:q=np.linalg.pinv(G,rcond=1e-11)@cal
    need(abs(cal@q)>np.finfo(float).eps,'Singular calibration');c=target*q/(cal@q)
    return c,float(c@G@c)

class NewAudit:
    def __init__(self,d,profile,code,legacy,smoke=False,acceptance=None):
        self.d=d;self.p=d['profile'];self.N=d['N'];self.smoke=smoke;self.profile=profile;self.code=code;self.legacy=legacy
        self.acceptance_path=acceptance;self.imports_used={}
        self.blocks={};self.targets={};self.edges={};self.states=[];self.modes=[];self.qrows=[];self.links=[];self.oldlinks=[];self.subspace_norms=[];self.basis_maps=[];self.edge_metrics=[];self.projections=[];self.coverage=[];self.targetrows=[];self.phase_checks=[]
    def identity(self):
        d,p=self.d,self.p;need(d['schema']=='n11-cpu-opt-kk-small-export-v1','Optimized export schema')
        need(d['N']==p['N'] and d['g']==p['g'],'Profile model');need(self.N==11 or self.smoke and self.N in (4,6),'N/smoke mode')
        need(d['profile_sha']==sha(self.profile) and p==tomllib.loads(self.profile.read_text()),'Exact profile pin')
        files={str(f.relative_to(self.code)).replace('\\','/'):sha(f) for f in sorted(self.code.rglob('*.jl'))}
        need(files==d['code_files_sha256'],'Exact production code files')
        raw_tree=hashlib.sha256('\n'.join(f'{k}:{v}' for k,v in sorted(files.items())).encode()).hexdigest()
        helper=sha(self.code.parent.parent/'migration/CheckpointImport.jl');tree=hashlib.sha256((raw_tree+'|import='+helper).encode()).hexdigest()
        need(raw_tree==d['code_tree_sha'] and helper==d['import_helper_sha'] and tree==d['code_sha'],'Production code tree and external import-helper pin')
        need(d['exporter_sha256']==sha(Path(__file__).with_name('export_new_kk.jl')),'New exporter source pin')
        need(files['ZhouGenerator.jl']==PINS['ZhouGenerator.jl'],'Generator convention')
        expected_sem=dict(N=self.N,g=p['g'],source_run_sha=p['source_run_sha256'],basis_sha=p['basis_sha256'],package_sha=PACKAGE,comp_sha='93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600',element_type='Float64',julia_version=d['source_run']['meta']['julia_version'],source_manifest_sha=p.get('source_manifest_sha','explicit_low_N_fixture'),physical_model_sha=files['physical_model.jl'],c2_phase_sha=files['so5_c2_density_phase.jl'],generator_sha=files['ZhouGenerator.jl'],solver_contract='unfiltered_SR_tol1e-10_ncv_minD_max2k20_80_maxiter500_independent_complete_prefix_seeds71231_99871_v1',dense_solver_max_dimension=512,degenerate_C2_energy_tolerance=1e-7,H_residual_tolerance=1e-6,C2_residual_tolerance=1e-6,orthogonality_tolerance=1e-6,energy_guard=1e-5,independent_energy_tolerance=1e-7,independent_subspace_minimum=1-1e-5)
        need(d['semantic_identity']==expected_sem and tomllib.loads(d['semantic_canonical_toml'])==expected_sem and hashlib.sha256(d['semantic_canonical_toml'].encode()).hexdigest()==d['semantic_sha'],'Independent semantic/numerical contract')
        if self.N==11:need(p['source_manifest_sha']==sha(self.code.parent.parent/'migration/frozen_source_manifest.toml'),'Immutable original-source manifest pin')
        self.acceptance=None
        if d['import_receipts']:
            evidence=d['import_acceptance'];need(evidence is not None,'Imported payloads need acceptance')
            path=self.acceptance_path or Path(p['import_acceptance_manifest']);need(path.is_file() and sha(path)==evidence['sha'],'Independently supplied acceptance file hash')
            need(hashlib.sha256(evidence['text'].encode()).hexdigest()==evidence['sha'] and tomllib.loads(evidence['text'])==evidence['data']==tomllib.loads(path.read_text()),'Acceptance raw bytes/data binding')
            gate=evidence['data'];need(gate['schema']=='n11-cpu-opt-acceptance-v1' and gate['status']=='passed' and gate['checkpoint_reuse_authorized'] is True and gate['candidate_code_sha256']==tree and gate['semantic_sha256']==d['semantic_sha'],'Import release acceptance')
            need(gate['source_run_sha256']==p['source_run_sha256'] and gate['basis_sha256']==p['basis_sha256'],'Import acceptance original identity')
            if self.N==11:need(gate['real_N11_full_solver_performance_pass'] is True and gate['N4_N6_full_scientific_equivalence_pass'] is True,'Missing real scientific/performance acceptance')
            self.acceptance=gate
        need(d['run_payload_sha256']==p['source_run_sha256'] and d['basis_payload_sha256']==p['basis_sha256'],'Source run/basis pins')
        if self.N==11:need(p['g']==.9753477137817606 and d['run_payload_sha256']==RUN_SHA and d['basis_payload_sha256']==BASIS_SHA,'Frozen N11 identity')
        selected=[tuple(x) for x in d['selected_pairs']];need(len(set(selected))==len(selected) and all(x in PAIRS for x in selected),'Pair selection')
        if not self.smoke:need(set(selected)==set(PAIRS),'Production all-six-pair requirement')
        self.selected=selected
        need(len(d['originals'])==len(d['witnesses'])==len(d['projections'])==3*len(selected) and len(d['targets'])==4*len(selected) and len(d['edges'])==7*len(selected),'Complete source/target/edge inventory')
        h=d['checkpoint_sha256'];root=p['source_root'].rstrip('/');out=p['output_root'].rstrip('/')
        need(h[root+'/run.ckpt/payload.jls']==d['run_payload_sha256'] and h[root+'/segment_spaces.ckpt/payload.jls']==d['basis_payload_sha256'],'Run map binding')
        expected_paths={root+'/run.ckpt/payload.jls',root+'/segment_spaces.ckpt/payload.jls',out+'/kk/calibration.ckpt/payload.jls',root+'/blocks/s0_s1_L1/eig.ckpt/payload.jls',root+'/blocks/s0_s1_L1/result_h.ckpt/payload.jls'}
        for a,b in selected:
            for l in range(3):
                for ck in ['eig','result_h']:expected_paths.add(root+f'/blocks/s{a}_s{b}_L{l}/{ck}.ckpt/payload.jls')
                expected_paths.add(out+f'/kk/projections/s{a}_s{b}_L{l}.ckpt/payload.jls')
                for lf in ([1] if l==0 else [l-1,l,l+1]):expected_paths.add(out+f'/kk/edges/s{a}_s{b}_L{l}_to_L{lf}.ckpt/payload.jls')
            for l in range(4):expected_paths.add(out+f'/targets/s{a}_s{b}_L{l}.ckpt/payload.jls')
        need(set(h)==expected_paths and all(len(x)==64 and all(c in '0123456789abcdef' for c in x) for x in h.values()),'Complete checkpoint digest inventory')
        legacy_states={}
        if not self.smoke:
            report=json.loads((self.legacy/'audit.json').read_text());need(report['status']=='numerical_pass_finite_window' and report['run_payload_sha256']==RUN_SHA and report['basis_payload_sha256']==BASIS_SHA,'Historical audit identity')
            import csv
            need(report['output_sha256']['original_states.csv']==sha(self.legacy/'original_states.csv'),'Historical identity-table digest')
            with (self.legacy/'original_states.csv').open(newline='',encoding='utf-8-sig') as f:legacy_states={(int(r['sA']),int(r['sB']),int(r['L']),int(r['index'])):r for r in csv.DictReader(f)}
        for b in d['originals']:
            a,c,l=b['a'],b['b'],b['L'];key=(a,c,l);diag=b['diagnostics'];r=diag['meta'];rr=diag['rows'];name=f's{a}_s{c}_L{l}'
            need(key not in self.blocks and (a,c) in selected and l in range(3),'Source block uniqueness')
            need(h[root+'/blocks/'+name+'/eig.ckpt/payload.jls']==b['eig_sha'],'Original eig hash binding')
            need((r['si'],r['sj'],r['l'])==key and r['run']==d['source_run']['meta'],'Original metadata')
            E=np.array([x['energy'] for x in rr]);C=np.array([x['c2'] for x in rr]);need(len(E)>=1 and len(E)<=diag['dim'] and np.isfinite(E).all() and np.all(np.diff(E)>=0),'Original energy inventory');near(C,np.rint(C),'Original C2',atol=1e-5,rtol=0)
            for i,row in enumerate(rr,1):
                need(0<=row['rh']<=1e-6 and 0<=row['rc']<=1e-6 and abs(row['norm']-1)<=1e-6,'Original diagnostic residuals')
                state=dict(N=self.N,g=p['g'],run_sha=d['run_payload_sha256'],pair=f's{a}_s{c}',sA=a,sB=c,L=l,eig_sha=b['eig_sha'],index=i,energy=row['energy'],C2=row['c2'],H_residual=row['rh'],C2_residual=row['rc'],norm=row['norm'],state_key=f"{d['run_payload_sha256']}|{self.N}|{p['g']:.17g}|{a}|{c}|{l}|{b['eig_sha']}|{i}")
                if not self.smoke:
                    old=legacy_states[a,c,l,i];need(old['eig_sha']==b['eig_sha'] and old['state_key']==state['state_key'],'Frozen source gauge');near([float(old[k]) for k in ['energy','C2','H_residual','C2_residual','norm']],[state[k] for k in ['energy','C2','H_residual','C2_residual','norm']],'Exact original rows',atol=0,rtol=0)
                self.states.append(state)
            b.update(E=E,C=C,max_h=max(x['rh'] for x in rr));self.blocks[key]=b
        if not self.smoke:need(len(self.states)==739,'All original 739 states')
        self.state_map={(x['sA'],x['sB'],x['L'],x['index']):x for x in self.states}
        self.witness={}
        for w in d['witnesses']:
            key=w['a'],w['b'],w['L'];b=self.blocks[key];x=w['data'];need(key not in self.witness,'Duplicate witness')
            need(x['source_sha']==b['eig_sha'] and x['basis_sha']==p['basis_sha256'] and x['package_sha']==PACKAGE and x['code_sha']==tree and x['semantic_sha']==d['semantic_sha'],'Fresh compatibility witness identity')
            need(x['all_original_states_checked']==len(b['E']) and 0<=x['max_H_residual']<=1e-6 and 0<=x['max_C2_residual']<=1e-6 and 0<=x['orthogonality']<=1e-6 and 0<=x['max_C2_label_difference']<=1e-6,'Fresh original-vector checks');self.witness[key]=w
        for target in d['targets']:
            t=target['data'];a,b,l=t['a'],t['b'],t['l'];key=a,b,l;need(key not in self.targets and (a,b) in selected and l in range(4),'Target key')
            need(h[out+f'/targets/s{a}_s{b}_L{l}.ckpt/payload.jls']==target['sha'],'Target digest binding')
            self.producer_gate('target',out+f'/targets/s{a}_s{b}_L{l}.ckpt',t)
            need(t['package_sha']==PACKAGE and t['source_run_sha']==p['source_run_sha256'] and t['basis_sha']==p['basis_sha256'],'Target source physics')
            E=matrix(t,'E');C=matrix(t['d'],'C2');rh=matrix(t['d'],'rh');rc=matrix(t['d'],'rc');dim=t['dim']
            need(len(E)==len(C)==len(rh)==len(rc) and 0<len(E)<=dim and np.all(np.diff(E)>=0),'Target inventory')
            near(C,np.rint(C),'Target C2',atol=1e-5,rtol=0);need(np.min(rh)>=0 and max(rh)<=1e-6 and np.min(rc)>=0 and max(rc)<=1e-6 and 0<=t['d']['orthogonality']<=1e-6,'Fresh target residuals/orthogonality')
            required=max(max(self.blocks[a,b,li]['E']) for li in range(3) if l in ([1] if li==0 else [li-1,li,li+1]))
            near(t['required_energy'],required,'Target required energy');near(t['guard_energy'],required,'Target guard energy')
            need(t['status']=='guarded_lowest_window' and (len(E)==dim or len(E)>1 and E[-1]-E[-2]>1e-5 and E[-1]>required+1e-5),'Target global guard')
            if t['provenance']=='frozen_hash_pinned_unfiltered_lowest_prefix_with_fresh_H_C2_action_check':
                old=self.blocks[a,b,l];need(t['original_eig_sha']==old['eig_sha'] and dim==old['diagnostics']['dim'],'Reused target origin');near(E,old['E'],'Reused target energy',atol=0,rtol=0)
                near(C,old['C'],'Reused target Casimir labels',atol=1e-6,rtol=0)
            else:
                need(t['provenance'] in ['exact_dense_all_eigenvalues','unfiltered_SR_random_full_basis'],'Unfiltered target solver')
                need(t['converged']>=t['requested'] and t['independent_seed']==99871+100*a+10*b+l and t['independent_max_energy_error']<=1e-7,'Independent target solve evidence')
                need(t['independent_min_subspace_singular_value']>=1-1e-5 and t['independent_converged']>=len(E) and t['independent_provenance'] in ['exact_dense_all_eigenvalues','unfiltered_SR_random_full_basis'] and 0<=t['independent_max_H_residual']<=1e-6 and 0<=t['independent_max_C2_residual']<=1e-6 and 0<=t['independent_orthogonality']<=1e-6,'Independent target subspace/residual evidence')
            target.update(E=E,C=C,rh=rh,rc=rc,max_h=max(rh));self.targets[key]=target
            for i in range(len(E)):self.targetrows.append(dict(pair=f's{a}_s{b}',L=l,eig_sha=target['sha'],index=i+1,energy=E[i],C2=C[i],dimension=dim,global_frontier=None if len(E)==dim else E[-1],provenance=t['provenance'],H_residual=rh[i],C2_residual=rc[i]))
    def producer_gate(self,kind,path,record):
        d=self.d;m=record['identity'] if kind=='kk_edge' else record
        expected_runner=d['code_files_sha256']['run_kk.jl' if kind=='kk_edge' else 'extend_targets.jl']
        if path not in d['import_receipts']:
            need(m['code_sha']==d['code_sha'] and m['runner_sha']==expected_runner and m['package_sha']==PACKAGE and record['semantic_sha']==d['semantic_sha'],'Native checkpoint semantic/source identity')
            return
        bundle=d['import_receipts'][path];r=bundle['data'];gate=self.acceptance
        need(gate is not None and hashlib.sha256(bundle['text'].encode()).hexdigest()==bundle['sha'] and tomllib.loads(bundle['text'])==r,'Import receipt raw bytes binding')
        need(r['schema']=='zhou-semantic-checkpoint-import-v1' and r['kind']==kind and r['payload_sha256']==d['checkpoint_sha256'][path+'/payload.jls'],'Import payload binding')
        need(r['original_payload_and_producer_metadata_unchanged'] is True,'Imported payload preservation assertion')
        need(r['acceptance_manifest_sha256']==d['import_acceptance']['sha'] and r['semantic_sha256']==d['semantic_sha'] and r['semantic_identity']==r['producer_semantic_identity']==d['semantic_identity'],'Import physical contract/gate')
        need(r['consumer_code_sha256']==d['code_sha'] and r['consumer_profile_sha256']==d['profile_sha'],'Import consumer signature')
        need(r['producer_code_sha256']==m['code_sha'] and m['code_sha'] in gate['accepted_producer_code_sha256'] and r['producer_profile_sha256']==m['profile_sha'] and m['profile_sha'] in gate['accepted_producer_profile_sha256'],'Authenticated old code/profile')
        need(r['producer_runner_sha256']==m['runner_sha'] and m['runner_sha'] in gate['accepted_producer_runner_sha256'] and r['producer_package_sha256']==m['package_sha']==PACKAGE,'Authenticated old runner/package')
        expected_status='passed_import_target_contract' if kind=='target' else 'passed_import_raw_edge_requires_reprojection';need(r['validation_status']==expected_status,'Import validation scope')
        if kind=='target':need(r['index_sha256']==d['metadata_index_sha256'][path],'Imported index digest')
        else:need(r['original_source_eig_sha256']==m['source_sha'] and r['target_payload_sha256']==m['target_sha'],'Imported edge original gauges')
        self.imports_used[path]=dict(receipt_sha=bundle['sha'],payload_sha=r['payload_sha256'],kind=kind,producer_code_sha=m['code_sha'],producer_profile_sha=m['profile_sha'])
    def edges_and_calibration(self):
        d,p=self.d,self.p;files=d['code_files_sha256'];cal=d['calibration'];self.c=matrix(cal,'coefficients')
        if self.N==11:near(self.c,LEGACY_COEFF,'Frozen calibrated coefficients',atol=0,rtol=0)
        for e in d['edges']:
            a,b,li,lf=e['a'],e['b'],e['li'],e['lf'];key=a,b,li,lf;need(key not in self.edges and lf in ([1] if li==0 else [li-1,li,li+1]),'Allowed unique edge')
            S,T=self.blocks[a,b,li],self.targets[a,b,lf];identity=e['identity']
            self.producer_gate('kk_edge',p['output_root'].rstrip('/')+f'/kk/edges/s{a}_s{b}_L{li}_to_L{lf}.ckpt',e)
            need(identity['source_sha']==S['eig_sha'] and identity['target_sha']==T['sha'] and identity['generator_sha']==files['ZhouGenerator.jl'] and identity['package_sha']==PACKAGE,'Edge original/target/generator identity')
            need(e['source_dim']==S['diagnostics']['dim'] and e['target_dim']==T['data']['dim'],'Edge basis dimensions')
            for f,x in [('source_E',S['E']),('source_C2',S['C']),('target_E',T['E']),('target_C2',T['C'])]:near(e[f],x,'Exact edge '+f,atol=0,rtol=0)
            atol=max(1e-8,10*(S['max_h']+T['max_h']));near(e['energy_atol'],atol,'Lowering tolerance',atol=1e-15,rtol=0)
            full=len(T['E'])==T['data']['dim'];need(e['target_full']==full and finite_float(e['target_frontier'])==(math.inf if full else T['E'][-1]),'Target frontier identity')
            A,B=(np.asarray(m,float) for m in e['overlaps']);adapt=dict(source_energy=e['source_E'],target_energy=e['target_E'],overlap_density=A,overlap_pair=B,image_gram=e['image_gram'])
            M,exact,cap=check_gram(adapt,self.c);mask=abs(T['C'][:,None]-S['C'][None,:])>1e-5
            # c^T G c can lose all significant digits for a nearly null vacuum
            # image. Bound arithmetic cancellation from the actual four terms;
            # preserve the signed raw result rather than inserting a fake zero.
            G=np.asarray(e['image_gram'],float);term_sum=np.sum(abs(self.c[None,:,None]*G*self.c[None,None,:]),axis=(1,2))
            gamma12=12*np.finfo(float).eps/(1-12*np.finfo(float).eps);arithmetic_bound=gamma12*term_sum
            need(np.all(exact>=-arithmetic_bound),'Negative combined Gram norm beyond arithmetic cancellation bound')
            need(all(np.linalg.norm(m*mask)<=1e-6*max(1,np.linalg.norm(m)) for m in (A,B)),'C2 selection rule')
            e.update(M=M,exact=exact,captured=cap,term_sum=term_sum,arithmetic_bound=arithmetic_bound)
            if li==lf:
                overlap=matrix(e,'basis_overlap');near(overlap.T@overlap,np.eye(len(S['E'])),'Full original-source target-span containment',atol=2e-6,rtol=0)
                need(overlap.shape==M.shape,'Basis overlap shape')
                need(np.linalg.norm((T['E'][:,None]-S['E'][None,:])*overlap)<=2e-6*max(1,np.sqrt(len(S['E']))),'Basis energy intertwining')
                need(np.linalg.norm((T['C'][:,None]-S['C'][None,:])*overlap)<=2e-5*max(1,np.sqrt(len(S['E']))),'Basis C2 intertwining')
                for m in (A,B):near(overlap.T@m,(overlap.T@m).T,'Same-L Hermiticity in original gauge',atol=2e-6,rtol=1e-7)
                e['B']=overlap
            self.edges[key]=e
        for a,b in self.selected:
            one,two=self.edges[a,b,1,1]['B'],self.edges[a,b,2,2]['B']
            for i in (0,1):
                forward=two.T@np.asarray(self.edges[a,b,1,2]['overlaps'][i]);backward=one.T@np.asarray(self.edges[a,b,2,1]['overlaps'][i]);near(backward,-np.sqrt(5/3)*forward.T,'Gauge-aligned L2/L1 signed conjugacy',atol=2e-6,rtol=1e-7)
            self.phase_checks.append(dict(pair=f's{a}_s{b}',relation='B1^T M21 = -sqrt(5/3) (B2^T M12)^T',status='pass'))
            T0=self.targets[a,b,0];S0=self.blocks[a,b,0]
            if T0['data'].get('original_eig_sha')==S0['eig_sha']:
                near(T0['E'],S0['E'],'Exact inherited L0 gauge',atol=0,rtol=0)
                need(T0['data']['provenance']=='frozen_hash_pinned_unfiltered_lowest_prefix_with_fresh_H_C2_action_check' and T0['data']['dim']==S0['diagnostics']['dim'],'L0 identity overlap provenance')
                T0['B']=np.eye(len(S0['E']))
                for i in (0,1):
                    forward=one.T@np.asarray(self.edges[a,b,0,1]['overlaps'][i]);backward=np.asarray(self.edges[a,b,1,0]['overlaps'][i]);near(backward,-np.sqrt(3)*forward.T,'Gauge-aligned L1/L0 signed conjugacy',atol=2e-6,rtol=1e-7)
                self.phase_checks.append(dict(pair=f's{a}_s{b}',relation='M10 = -sqrt(3) (B1^T M01)^T; B0=I by exact inherited eig SHA',status='pass'))
            elif not self.smoke:raise ValueError('Production original-gauge L0 mapping needs exact inherited target or an explicit B0 overlap')
            for l in (0,1,2):
                target=self.targets[a,b,l];original=self.blocks[a,b,l];mapping=target.get('B') if l==0 else self.edges[a,b,l,l]['B']
                if mapping is None:continue
                for t,s in np.ndindex(mapping.shape):self.basis_maps.append(dict(pair=f's{a}_s{b}',L=l,target_eig_sha=target['sha'],original_eig_sha=original['eig_sha'],target_index=t+1,original_index=s+1,real=mapping[t,s],imag=0.,provenance='asserted_exact_inherited_frozen_vectors' if l==0 else 'measured_target_V_dagger_original_V'))
        # Calibrate only from fresh edge data and original current scale.
        e=self.edges[0,0,0,1];S=self.blocks[0,0,0];T=self.targets[0,0,1];ids=np.flatnonzero(abs(S['C'])<1e-5);v,s=ids[:2]
        J=d['calibration_current'];jr=J['diagnostics']['rows'];jm=J['diagnostics']['meta'];need(jm['run']==d['source_run']['meta'] and (jm['si'],jm['sj'],jm['l'])==(0,1,1),'Current run/block identity')
        need(J['sha']==d['checkpoint_sha256'][p['source_root'].rstrip('/')+'/blocks/s0_s1_L1/eig.ckpt/payload.jls'],'Current checkpoint hash binding')
        if (0,1,1) in self.blocks:need(J['sha']==self.blocks[0,1,1]['eig_sha'] and jr==self.blocks[0,1,1]['diagnostics']['rows'],'Current exact original block')
        current=min((i for i,r in enumerate(jr) if abs(r['c2']-3)<1e-5),key=lambda i:jr[i]['energy']);EJ=jr[current]['energy'];alpha=2/(EJ-S['E'][v]);delta=alpha*(S['E'][s]-S['E'][v]);ds=np.flatnonzero(abs(T['C'])<1e-5);desc=ds[np.argmin(abs(T['E'][ds]-S['E'][s]-1/alpha))]
        amps=np.array([np.asarray(x)[desc,s] for x in e['overlaps']]);phase=np.sign(amps[np.argmax(abs(amps))]);need(phase!=0,'Nonzero calibration');fit,leak=fit_gram(np.asarray(e['image_gram'])[v],amps*phase,np.sqrt(2*delta))
        near(fit,self.c,'Independent generator fit',atol=1e-5,rtol=0);need([cal['vacuum'],cal['singlet'],cal['current'],cal['descendant']]==[v+1,s+1,current+1,desc+1],'Calibration original indices')
        need(cal['current_sha']==J['sha'] and cal['edge_identity']==e['identity'] and cal['profile_sha']==d['profile_sha'],'Calibration provenance')
        near(cal['alpha'],alpha,'Current alpha',atol=1e-10);near(cal['E0'],S['E'][v],'Vacuum');near(cal['leakage'],leak,'Calibrated leakage',atol=1e-7);near(cal['calibration_error'],amps@fit*phase-np.sqrt(2*delta),'Calibration residual',atol=1e-8)
        if self.N==11:near(alpha,.6274643111551614,'Legacy alpha',atol=1e-10);near(leak,.0005768858496887769,'Legacy leakage',atol=1e-7)
        self.cal=dict(N=self.N,g=p['g'],coefficients=self.c,alpha=alpha,vacuum_energy=S['E'][v],current_energy=EJ,delta_s=delta,phase=int(phase),vacuum_index=v+1,singlet_index=s+1,descendant_index=desc+1,leakage=leak)
    def replay(self):
        seen=set()
        for r in self.d['projections']:
            a,b,li=r['a'],r['b'],r['L'];key=a,b,li;S=self.blocks[key];need(key not in seen,'Duplicate projection block');seen.add(key)
            need(r['source_sha']==S['eig_sha'] and r['source_indices']==list(range(1,len(S['E'])+1)) and r['profile_sha']==self.d['profile_sha'] and r['runner_sha']==self.d['code_files_sha256']['run_kk.jl'] and r['calibration']==self.d['calibration'],'Projection provenance')
            near(r['source_E'],S['E'],'Projection source energy',atol=0,rtol=0);near(r['source_C2'],S['C'],'Projection source C2',atol=0,rtol=0)
            ls=[1] if li==0 else [li-1,li,li+1];edges=[self.edges[a,b,li,lf] for lf in ls]
            need(r['edge_identities']==[e['identity'] for e in edges],'Projection edge lineage')
            need([x[0] for x in r['threshold_channels']]==list(THRESHOLDS) and r['channels']==r['threshold_channels'][2][1],'Projection threshold list')
            for threshold,channels in r['threshold_channels']:
                need(len(channels)==len(set(round(x) for x in S['C'])) and len({x['C2'] for x in channels})==len(channels),'C2 channel coverage')
                for ch in channels:
                    c2=ch['C2'];allsrc=np.flatnonzero(abs(S['C']-c2)<1e-5);src=np.array([i for i in allsrc if all(S['E'][i]<finite_float(e['target_frontier'])-e['energy_atol'] for e in edges)],int)
                    excluded=np.setdiff1d(allsrc,src);need(ch['source_ids']==(src+1).tolist() and ch['excluded_ids']==(excluded+1).tolist() and ch['missing_L']==[],'Exact projection source guard')
                    need(len(src)==len(allsrc),'Production needs every original source globally guarded')
                    K2=np.zeros((len(src),len(src)));empty=[];imaged=[]
                    for lf,e in zip(ls,edges):
                        T=self.targets[a,b,lf];ti=np.flatnonzero(abs(T['C']-c2)<1e-5)
                        if not len(ti):empty.append(lf)
                        M=e['M'][np.ix_(ti,src)];K=M*(T['E'][ti,None]<S['E'][src][None,:]-e['energy_atol']);K2+=(2*lf+1)/(2*li+1)*(K.T@K)
                        cap=np.sum(M*M,axis=0);exact=e['exact'][src];need(np.all(cap<=exact+1e-8*np.maximum(1,exact)),'C2 capture bound')
                        imaged.append(dict(target_L=lf,source_indices=(src+1).tolist(),exact_image_norm2=exact,captured_C2_norm2=cap,missing_window_norm2=np.maximum(exact-cap,0)))
                    need(ch['globally_guarded_empty_target_L']==empty,'Explicit proven-empty C2 channels')
                    sol=solve_projection(K2,S['E'][src],threshold);Q=matrix(ch,'Q',(len(src),0));near(ch['K2'],K2,'Independent all-angular K2',atol=2e-7)
                    near(ch['k2_values'],sol['k2_values'],'K2 spectrum',atol=2e-7);near(Q.T@Q,np.eye(Q.shape[1]),'Q orthogonality');near(Q@Q.T,sol['Q']@sol['Q'].T,'Low-K2 subspace',atol=2e-7)
                    near(ch['energies'],sol['energies'],'Mixed energies',atol=2e-7);near(Q.T@(S['E'][src,None]*Q),np.diag(sol['energies']),'Mixed projected H',atol=2e-7)
                    residual=np.linalg.norm(S['E'][src,None]*Q-Q*sol['energies'],axis=0);near(ch['energy_mixing_residual'],residual,'Hmix residual',atol=2e-7)
                    need(ch['CFT_primary_certified'] is False and ch['status']=='finite_saved_window_complete_K_action','Coverage semantics')
                    pair=f's{a}_s{b}';rec=dict(pair=pair,L=li,C2=c2,threshold=threshold,source_indices=(src+1).tolist(),source_eig_sha=S['eig_sha'],Q=Q,k2_matrix=K2,k2_values=sol['k2_values'],energies=sol['energies'],energy_residuals=residual,status='projected_saved_window_only',globally_guarded_empty_target_L=empty)
                    self.projections.append(rec);self.coverage.append(dict(pair=pair,L=li,C2=c2,threshold=threshold,source_indices=(src+1).tolist(),excluded_source_indices=[],missing_target_L=[],status='finite_saved_window_complete_K_action',image_norms=imaged))
                    for j,en in enumerate(sol['energies']):
                        pid=f'{pair}_L{li}_C2{c2}_t{threshold:g}_m{j+1}'
                        self.modes.append(dict(projection_id=pid,pair=pair,L=li,C2=c2,mode=j+1,threshold=threshold,energy=en,delta=self.cal['alpha']*(en-self.cal['vacuum_energy']),Hmixres=residual[j],K2_expectation=Q[:,j]@K2@Q[:,j],status='projected_saved_window_only',source_eig_sha=S['eig_sha']))
                        for x,i in enumerate(src):self.qrows.append(dict(projection_id=pid,pair=pair,L=li,C2=c2,mode=j+1,source_index=i+1,source_state_key=self.state_map[a,b,li,i+1]['state_key'],real=Q[x,j],imag=0.))
        for (a,b,li,lf),e in self.edges.items():
            S,T=self.blocks[a,b,li],self.targets[a,b,lf]
            for s in range(len(S['E'])):self.edge_metrics.append(dict(pair=f's{a}_s{b}',source_L=li,target_L=lf,source_index=s+1,source_eig_sha=S['eig_sha'],target_eig_sha=T['sha'],full_image_norm2=e['exact'][s],full_image_norm2_term_abs_sum=e['term_sum'][s],full_image_norm2_arithmetic_bound=e['arithmetic_bound'][s],full_image_norm2_nonnegative_estimate=max(0,e['exact'][s]),full_image_norm2_status='roundoff_limited_zero' if e['exact'][s]<0 else 'nonnegative_measured',saved_target_capture_norm2=e['captured'][s],energy_atol=e['energy_atol'],globally_guarded=S['E'][s]<finite_float(e['target_frontier'])-e['energy_atol']))
            for t,s in np.ndindex(e['M'].shape):self.links.append(dict(pair=f's{a}_s{b}',source_L=li,target_L=lf,source_index=s+1,target_index=t+1,source_eig_sha=S['eig_sha'],target_eig_sha=T['sha'],amplitude=e['M'][t,s],weight=(2*lf+1)/(2*li+1),same_C2=abs(S['C'][s]-T['C'][t])<1e-5,strictly_lowering=T['E'][t]<S['E'][s]-e['energy_atol']))
            B=self.edges[a,b,lf,lf]['B'] if lf in (1,2) else T.get('B')
            oldM=B.T@e['M'] if B is not None else None
            if oldM is not None:
                oldT=self.blocks[a,b,lf]
                for t,s in np.ndindex(oldM.shape):self.oldlinks.append(dict(pair=f's{a}_s{b}',source_L=li,target_L=lf,source_index=s+1,target_index=t+1,source_eig_sha=S['eig_sha'],target_eig_sha=oldT['eig_sha'],new_target_eig_sha=T['sha'],amplitude=oldM[t,s],weight=(2*lf+1)/(2*li+1),same_C2=abs(S['C'][s]-oldT['C'][t])<1e-5,strictly_lowering=oldT['E'][t]<S['E'][s]-e['energy_atol'],mapping='B_target_dagger_M; exact_original_gauge'))
                norm_old=np.sum(oldM*oldM,axis=0)
                need(np.all(norm_old<=e['captured']+2e-6*np.maximum(1,e['captured'])),'Old-target capture exceeds new saved target span')
            else:norm_old=np.zeros(len(S['E']))
            for s in range(len(S['E'])):self.subspace_norms.append(dict(pair=f's{a}_s{b}',source_L=li,target_L=lf,source_index=s+1,source_eig_sha=S['eig_sha'],new_target_eig_sha=T['sha'],mapping_status='old_target_gauge_available' if oldM is not None else 'no_original_L3_target' if lf==3 else 'missing_original_target_gauge_overlap',exact_image_norm2=e['exact'][s],new_target_saved_norm2=e['captured'][s],original_target_subspace_captured_norm2=norm_old[s] if oldM is not None else None,outside_original_target_subspace_norm2=max(0,e['captured'][s]-norm_old[s]) if oldM is not None else None,outside_new_saved_target_norm2=max(0,e['exact'][s]-e['captured'][s])))
        return self
    def run(self):
        self.identity();self.edges_and_calibration();self.replay()
        need(set(self.imports_used)==set(self.d['import_receipts']),'Unconsumed or unexpected import receipts')
        expected_indexes={self.p['output_root'].rstrip('/')+f'/targets/s{a}_s{b}_L{l}.ckpt' for a,b in self.selected for l in range(4)}
        need(set(self.d['metadata_index_sha256'])==expected_indexes,'Exact target metadata-index inventory')
        return self
    def write(self,out,export):
        need(not out.exists(),'Refusing overwrite independent audit');out.mkdir(parents=True)
        for name,rows in [('original_states',self.states),('projected_states',self.modes),('projection_coefficients',self.qrows),('generator_links',self.links),('generator_links_old_basis',self.oldlinks),('generator_subspace_norms',self.subspace_norms),('target_basis_maps',self.basis_maps),('edge_metrics',self.edge_metrics),('target_states',self.targetrows),('channel_coverage',self.coverage)]:save_csv(out/(name+'.csv'),rows)
        save_json(out/'projections.json',self.projections);save_json(out/'calibration.json',self.cal)
        report=dict(schema='n11-complete-kk-export-v1',status='smoke_numerical_pass' if self.smoke else 'numerical_pass_finite_window',N=self.N,g=self.p['g'],run_payload_sha256=self.d['run_payload_sha256'],basis_payload_sha256=self.d['basis_payload_sha256'],profile_sha256=self.d['profile_sha'],code_sha256=self.d['code_sha'],original_state_count=len(self.states),edge_count=len(self.edges),target_count=len(self.targets),source_angular_coverage=[0,1,2],thresholds=THRESHOLDS,mode_count_all_thresholds=len(self.modes),input_export_sha256=sha(export),exporter_sha256=self.d['exporter_sha256'],verifier_sha256=sha(__file__),historical_verifier_sha256=sha(Path(__file__).with_name('audit_v1.py')),checkpoint_sha256=self.d['checkpoint_sha256'],gauge_checks=self.phase_checks,limitations=['Finite saved source set; source frontier multiplets are not certified complete.','No strict CFT-primary classification. Same Casimir may alias SO5 irreps.','New target gauges are separate from original 739 source gauges.','Full candidate image Gram is per original source; mixed-Q uncaptured norm lacks cross-source Gram.','Target lowest-window solver and action witness diagnostics are independently checked as exported evidence; NumPy does not rerun large Hilbert-space operators.'])
        report['output_sha256']={x.name:sha(x) for x in out.iterdir() if x.is_file()};save_json(out/'audit.json',report);print(json.dumps({k:report[k] for k in ['status','N','original_state_count','edge_count','mode_count_all_thresholds']}))
def main():
    home=Path(__file__).resolve().parent;p=argparse.ArgumentParser();p.add_argument('export',type=Path);p.add_argument('output',type=Path);p.add_argument('--profile',type=Path,default=home.parent/'production/profile.toml');p.add_argument('--code',type=Path,default=home.parent/'production/code');p.add_argument('--legacy',type=Path,default=home/'results_final');p.add_argument('--acceptance',type=Path);p.add_argument('--smoke',action='store_true');a=p.parse_args()
    d=json.loads(a.export.read_text(encoding='utf-8-sig'));NewAudit(d,a.profile,a.code,a.legacy,a.smoke,a.acceptance).run().write(a.output,a.export)
if __name__=='__main__':main()
