"""Finite-N identity master and descendant paths in authenticated new target gauges.

The target/original map is B = V_target† V_original. No state correspondence is
inferred from an index or nearest energy. Two-step paths are computed only through
the explicitly mapped old intermediate subspace; the excluded first-step norm is
reported. Acting again on its orthogonal complement needs new source actions.
"""
from __future__ import annotations
import argparse,json,math
from pathlib import Path
import numpy as np
from atlas_join import LOCK,THRESHOLDS,rows,write_csv,sha,close

def need(ok,msg):
    if not ok:raise ValueError(msg)
def boolean(v):return str(v).lower()=='true'
def require_equal(a,b,tol=2e-6):need(np.max(abs(np.asarray(a)-np.asarray(b)),initial=0)<=tol,'matrix replay mismatch')
def authenticated_bundle(root,smoke=False):
    root=Path(root);p=root/'audit.json';d=json.loads(p.read_text())
    need(d['schema']=='n11-complete-kk-export-v1','new KK manifest schema')
    need(d['status']==('smoke_numerical_pass' if smoke else 'numerical_pass_finite_window'),'unverified new KK')
    need(d['N'] in ((4,6) if smoke else (11,)),'model N')
    if not smoke:
        for k in ('run_payload_sha256','basis_payload_sha256'):need(d[k]==LOCK[k],'frozen '+k)
        close(d['g'],LOCK['g'])
    for f,h in d['output_sha256'].items():need(Path(f).name==f and sha(root/f)==h,'export digest '+f)
    for f in ('original_states.csv','target_states.csv','generator_links.csv','target_basis_maps.csv','projected_states.csv','projection_coefficients.csv','edge_metrics.csv','calibration.json'):
        need(f in d['output_sha256'],'required authenticated export '+f)
    if (root/'generator_links_old_basis.csv').exists():need('generator_links_old_basis.csv' in d['output_sha256'],'unbound optional original-gauge links')
    return d

def assemble_map(B,Eold,Enew,Cold,Cnew):
    need(B.shape==(len(Enew),len(Eold)) and np.isfinite(B).all(),'B shape/finite')
    require_equal(B.conj().T@B,np.eye(len(Eold)))
    need(np.linalg.norm((Enew[:,None]-Eold[None,:])*B)<=2e-6*max(1,np.sqrt(len(Eold))),'B energy intertwining')
    need(np.linalg.norm((Cnew[:,None]-Cold[None,:])*B)<=2e-5*max(1,np.sqrt(len(Eold))),'B Casimir intertwining')
    return B

def mapped_action(K,B):
    """Return old-gauge action and orthogonal captured-target remainder per source."""
    old=B.conj().T@K;remainder=K-B@old
    need(np.linalg.norm(B.conj().T@remainder)<=4e-6*max(1,np.linalg.norm(K)),'nonorthogonal mapped remainder')
    return old,np.sum(abs(remainder)**2,axis=0)

class Identity:
    def __init__(self,root,smoke=False):
        self.root=Path(root);self.manifest=authenticated_bundle(root,smoke);self.smoke=smoke
        self.original={};self.target={};self.edges={};self.maps={};self.metrics={};self.modes={};self.Q={};self.source={};self.target_blocks={}
    def read_states(self):
        for name,dest in (('original_states.csv',self.original),('target_states.csv',self.target)):
            for r in rows(self.root/name):
                key=(r['pair'],int(r['L']),int(r['index']));need(key not in dest and key[2]>=1,'state uniqueness/index')
                for k in ('energy','C2'):r[k]=float(r[k]);need(math.isfinite(r[k]),'finite state')
                if name=='original_states.csv':
                    need(r['run_sha']==self.manifest['run_payload_sha256'],'source run')
                    if not self.smoke:need(r['eig_sha']==LOCK['original_blocks'][f'{key[0]}_L{key[1]}'],'source frozen SHA')
                dest[key]=r
        need(self.smoke or len(self.original)==739,'all739 original inventory')
        for states,blocks in ((self.original,self.source),(self.target,self.target_blocks)):
            for pair,L,_ in states:
                if (pair,L) not in blocks:
                    rr=[states[k] for k in sorted(states) if k[:2]==(pair,L)]
                    need([int(r['index']) for r in rr]==list(range(1,len(rr)+1)),'state prefix gap')
                    need(len({r['eig_sha'] for r in rr})==1,'mixed gauge block');blocks[pair,L]=rr
    def read_maps(self):
        for r in rows(self.root/'target_basis_maps.csv'):
            key=r['pair'],int(r['L']);i,j=int(r['target_index']),int(r['original_index'])
            need(key in self.source and key in self.target_blocks,'unknown B block')
            S,T=self.source[key],self.target_blocks[key]
            need(1<=i<=len(T) and 1<=j<=len(S),'B index')
            need(r['target_eig_sha']==T[i-1]['eig_sha'] and r['original_eig_sha']==S[j-1]['eig_sha'],'B gauge identity')
            if key[1]==0:
                need(r.get('provenance')=='asserted_exact_inherited_frozen_vectors','L0 identity map inheritance proof')
                close(float(r['real']),float(i==j),0);close(float(r['imag']),0,0)
            if key not in self.maps:self.maps[key]=np.full((len(T),len(S)),complex(float('nan')))
            need(not np.isfinite(self.maps[key][i-1,j-1]),'duplicate B entry');self.maps[key][i-1,j-1]=complex(float(r['real']),float(r['imag']))
        for key,B in self.maps.items():
            S,T=self.source[key],self.target_blocks[key]
            assemble_map(B,*[np.array([r[f] for r in block]) for f in ('energy','C2') for block in (S,T)])
        required=set(self.source) if not self.smoke else {k for k in self.source if k[1] in (1,2)}
        need(required.issubset(self.maps),'required original blocks need authenticated maps')
    def read_actions(self):
        for r in rows(self.root/'edge_metrics.csv'):
            key=(r['pair'],int(r['source_L']),int(r['target_L']),int(r['source_index']))
            need(key not in self.metrics,'duplicate image metric');self.metrics[key]=r
        for r in rows(self.root/'generator_links.csv'):
            pair=r['pair'];li,lf=int(r['source_L']),int(r['target_L']);i,j=int(r['source_index']),int(r['target_index'])
            S,T=self.source[pair,li],self.target_blocks[pair,lf];need(1<=i<=len(S) and 1<=j<=len(T),'action index')
            need(r['source_eig_sha']==S[i-1]['eig_sha'] and r['target_eig_sha']==T[j-1]['eig_sha'],'action gauge identity')
            same=abs(S[i-1]['C2']-T[j-1]['C2'])<1e-5;need(same==boolean(r['same_C2']),'Casimir mask')
            metric=self.metrics[pair,li,lf,i];tol=float(metric['energy_atol']);lower=T[j-1]['energy']<S[i-1]['energy']-tol
            need(lower==boolean(r['strictly_lowering']),'lowering mask');weight=(2*lf+1)/(2*li+1);close(float(r['weight']),weight)
            key=(pair,li,lf)
            if key not in self.edges:self.edges[key]=dict(M=np.full((len(T),len(S)),complex(float('nan'))),K=np.zeros((len(T),len(S)),complex),weight=weight)
            e=self.edges[key];need(not np.isfinite(e['M'][j-1,i-1]),'duplicate action')
            amp=complex(float(r['amplitude']));need(np.isfinite(amp),'finite action');e['M'][j-1,i-1]=amp
            if same and lower:e['K'][j-1,i-1]=amp
        for (pair,li),S in self.source.items():
            for lf in ([1] if li==0 else [li-1,li,li+1]):
                e=self.edges[pair,li,lf];need(np.isfinite(e['M']).all(),'incomplete action matrix')
                for i,s in enumerate(S,1):
                    metric=self.metrics[pair,li,lf,i];capture=float(np.sum(abs(e['M'][:,i-1])**2));full=float(metric['full_image_norm2'])
                    close(capture,float(metric['saved_target_capture_norm2']),max(1e-7,1e-7*abs(capture)))
                    if 'full_image_norm2_arithmetic_bound' in metric:
                        terms=float(metric['full_image_norm2_term_abs_sum']);bound=float(metric['full_image_norm2_arithmetic_bound']);eps=np.finfo(float).eps;derived=12*eps/(1-12*eps)*terms
                        need(math.isfinite(terms) and terms>=abs(full) and math.isfinite(bound) and bound>=0,'norm arithmetic scale')
                        close(bound,derived,max(1e-30,derived*1e-12))
                    else:bound=0.
                    need(capture<=full+bound+1e-7*max(1,full) and full>=-bound,'full image norm gate beyond authenticated arithmetic bound')
                    metric['_arithmetic_bound']=bound;metric['_norm_status']='negative_raw_within_derived_contraction_roundoff' if full<0 else 'nonnegative_raw'
                    need(boolean(metric['globally_guarded']),'all original sources require global target guard')
                if (pair,lf) in self.maps:
                    e['mapped'],e['outside_old_norm2']=mapped_action(e['K'],self.maps[pair,lf]);e['mapping_status']='authenticated_B_map'
                else:
                    e['mapped']=None;e['outside_old_norm2']=np.sum(abs(e['K'])**2,axis=0) if lf==3 else None
                    e['mapping_status']='L3_has_no_original_source_catalogue' if lf==3 else 'smoke_missing_authenticated_B0; original_subspace_remainder_unavailable'
        old_export=self.root/'generator_links_old_basis.csv'
        if old_export.exists():
            seen=set();full_maps={k:self.maps[k[0],k[2]].conj().T@e['M'] for k,e in self.edges.items() if (k[0],k[2]) in self.maps}
            for r in rows(old_export):
                key=r['pair'],int(r['source_L']),int(r['target_L']);i,j=int(r['source_index']),int(r['target_index'])
                need(key in full_maps and 1<=j<=full_maps[key].shape[0] and 1<=i<=full_maps[key].shape[1],'mapped audit index')
                need((*key,i,j) not in seen,'duplicate mapped audit link');seen.add((*key,i,j))
                need(r['source_eig_sha']==self.source[key[0],key[1]][i-1]['eig_sha'] and r['target_eig_sha']==self.source[key[0],key[2]][j-1]['eig_sha'] and r['new_target_eig_sha']==self.target_blocks[key[0],key[2]][0]['eig_sha'],'mapped audit gauge')
                require_equal(full_maps[key][j-1,i-1],complex(float(r['amplitude'])),2e-6)
            need(len(seen)==sum(m.size for m in full_maps.values()),'mapped audit export incomplete')
    def read_projections(self):
        for r in rows(self.root/'projected_states.csv'):
            pid=r['projection_id'];need(pid not in self.modes,'projection id duplicate');key=r['pair'],int(r['L'])
            need(r['source_eig_sha']==self.source[key][0]['eig_sha'],'projection source gauge')
            self.modes[pid]=r;self.Q[pid]=np.zeros(len(self.source[key]),complex)
        seen=set()
        for r in rows(self.root/'projection_coefficients.csv'):
            pid=r['projection_id'];m=self.modes[pid];key=r['pair'],int(r['L']);i=int(r['source_index'])
            need(key==(m['pair'],int(m['L'])) and int(r['mode'])==int(m['mode']) and 1<=i<=len(self.Q[pid]),'coefficient identity/index')
            need((pid,i) not in seen and self.source[key][i-1]['state_key']==r['source_state_key'],'coefficient exact source identity');seen.add((pid,i))
            self.Q[pid][i-1]=complex(float(r['real']),float(r['imag']))
        self.K2={};self.groups={}
        for key,S in self.source.items():
            pair,L=key;self.K2[key]=sum(e['weight']*(e['K'].conj().T@e['K']) for (p,li,lf),e in self.edges.items() if (p,li)==key)
        for pid,r in self.modes.items():
            key=r['pair'],int(r['L']);q=self.Q[pid];need(np.isfinite(q).all(),'finite Q');close(float(np.vdot(q,q).real),1,1e-7)
            E=np.array([s['energy'] for s in self.source[key]]);C=np.array([s['C2'] for s in self.source[key]])
            close(float(np.vdot(q,E*q).real),float(r['energy']),2e-7);close(float(np.linalg.norm((E-float(r['energy']))*q)),float(r['Hmixres']),2e-7)
            need(np.linalg.norm((C-float(r['C2']))*q)<1e-5,'Q Casimir purity')
            close(float(np.vdot(q,self.K2[key]@q).real),float(r['K2_expectation']),2e-7)
            self.groups.setdefault((*key,float(r['threshold'])),[]).append(pid)
        # Completeness of each low-K subspace is checked independently of labels.
        for key,K2 in self.K2.items():
            for threshold in THRESHOLDS:
                ids=self.groups.get((*key,threshold),[]);Q=np.column_stack([self.Q[p] for p in ids]) if ids else np.empty((len(K2),0),complex)
                require_equal(Q.conj().T@Q,np.eye(Q.shape[1]),2e-7)
                ev,U=np.linalg.eigh((K2+K2.conj().T)/2);low=U[:,ev<=threshold]
                require_equal(Q@Q.conj().T,low@low.conj().T,2e-6)
    def run(self):self.read_states();self.read_maps();self.read_actions();self.read_projections();return self
    def write(self,out,atlas=None):
        out=Path(out);need(not out.exists(),'preserve prior analysis');out.mkdir(parents=True)
        cal=json.loads((self.root/'calibration.json').read_text());alpha=float(cal['alpha']);e0=float(cal['vacuum_energy'])
        parity={}
        if atlas:
            for pair in ('s0_s0','s1_s1','s2_s2'):
                p=Path(atlas)/f'parity_n11_{pair}.csv';need(sha(p)==p.with_suffix('.csv.sha256').read_text().strip(),'parity digest')
                for r in rows(p):
                    key=pair,int(r['L']),int(r['index']);s=self.original[key];close(s['energy'],float(r['energy']));close(s['C2'],float(r['C2']))
                    parity[key]=(float(r['exchange_expectation']),float(r['exchange_residual']))
        anchors={('s0_s0',0,1):('vacuum',1),('s0_s0',0,2):('phi',-1),('s0_s0',0,3):('internal_T14',1),('s0_s0',0,5):('S',1),('s0_s0',2,2):('stress',1)} if not self.smoke else {}
        master=[];edge_rows=[];projected=[];mapped=[];paths=[]
        for key,s in sorted(self.original.items()):
            pair,L,i=key;block=self.source[pair,L];K2=self.K2[pair,L];r=dict(s)
            r.update(delta=alpha*(s['energy']-e0),raw_K2_complete_saved_target=float(K2[i-1,i-1].real),angular_target_L=','.join(map(str,[1] if L==0 else [L-1,L,L+1])),all_original_sources_globally_guarded=True,SO5_irrep_status='Casimir_only_not_unique_irrep',source_frontier_multiplet_status='original_saved_frontier_not_certified_complete',physical_parity='unassigned',CFT_primary_certified=False)
            if key in parity:r.update(raw_exchange_expectation=parity[key][0],raw_exchange_residual=parity[key][1])
            if key in anchors:r.update(anchored_role=anchors[key][0],physical_parity=anchors[key][1],role_evidence='previous_independently_validated_N11_representative')
            for th in THRESHOLDS:
                ids=self.groups.get((pair,L,th),[]);weights=[abs(self.Q[p][i-1])**2 for p in ids];total=float(sum(weights));best=int(np.argmax(weights)) if weights else None
                r[f'low_K_subspace_weight_t{th}']=total;r[f'best_projection_id_t{th}']=ids[best] if best is not None else ''
                r[f'finite_window_class_t{th}']='mostly_low_K_subspace_candidate' if total>=.9 else 'mixed_low_and_high_K_subspaces' if total>.1 else 'lowering_dominated_in_saved_window'
            master.append(r)
        for (pair,li,lf),e in self.edges.items():
            for i,s in enumerate(self.source[pair,li],1):
                metric=self.metrics[pair,li,lf,i];cap=float(np.sum(abs(e['K'][:,i-1])**2));outside=float(e['outside_old_norm2'][i-1]) if e['outside_old_norm2'] is not None else '';old=max(0,cap-outside) if outside!='' else ''
                edge_rows.append(dict(source_state_key=s['state_key'],pair=pair,source_L=li,target_L=lf,source_index=i,source_eig_sha=s['eig_sha'],target_eig_sha=self.target_blocks[pair,lf][0]['eig_sha'],weight=e['weight'],saved_lowering_norm2=cap,mapped_original_target_norm2=old,outside_original_target_subspace_norm2=outside,full_unfiltered_image_norm2_raw=float(metric['full_image_norm2']),full_norm_arithmetic_bound=metric['_arithmetic_bound'],full_norm_roundoff_status=metric['_norm_status'],saved_unfiltered_capture_norm2=float(metric['saved_target_capture_norm2']),outside_saved_window_unfiltered_norm2_nonnegative_estimate=max(0,float(metric['full_image_norm2'])-float(metric['saved_target_capture_norm2'])),remainder_status=e['mapping_status']))
            if e['mapped'] is not None:
                for j,i in np.ndindex(e['mapped'].shape):
                    z=e['mapped'][j,i];mapped.append(dict(pair=pair,source_L=li,target_L=lf,source_index=i+1,target_index=j+1,source_state_key=self.source[pair,li][i]['state_key'],target_state_key=self.source[pair,lf][j]['state_key'],real=z.real,imag=z.imag,meaning='B_target_dagger_times_newtarget_strict_lowering_action'))
        for pid,r in self.modes.items():
            pair,L=r['pair'],int(r['L']);q=self.Q[pid];s=dict(r);s['H_mixing_delta']=float(r['Hmixres'])*alpha;s['identity_status']='finite_window_low_K_candidate' if s['H_mixing_delta']<=.05 else 'H_mixing_limited_candidate';s['CFT_primary_certified']=False
            for (p,li,lf),e in self.edges.items():
                if (p,li)!=(pair,L):continue
                image=e['K']@q;captured=float(np.vdot(image,image).real)
                residual=image-self.maps[pair,lf]@(self.maps[pair,lf].conj().T@image) if (pair,lf) in self.maps else image if lf==3 else None
                s[f'lowering_saved_norm2_to_L{lf}']=captured;s[f'outside_original_subspace_norm2_to_L{lf}']=float(np.vdot(residual,residual).real) if residual is not None else ''
            s['mixed_Q_outside_saved_window_norm2']='unavailable_cross_source_full_image_Gram_not_exported';projected.append(s)
        for pair,L in self.source:
            if L!=0:continue
            first=self.edges[pair,0,1];second=self.edges[pair,1,0]
            if second['mapped'] is None or first['mapped'] is None:
                paths.append(dict(pair=pair,status='unavailable_smoke_two_step_path_missing_authenticated_map'));continue
            chain=second['mapped']@first['mapped']
            for i,s in enumerate(self.source[pair,0]):
                if abs(s['C2'])>1e-5:continue
                for j,t in enumerate(self.source[pair,0]):
                    if abs(t['C2'])>1e-5:continue
                    z=chain[j,i];physical=-z/math.sqrt(3)
                    paths.append(dict(source_state_key=s['state_key'],target_state_key=t['state_key'],source_index=i+1,target_index=j+1,pair=pair,reduced_product_real=z.real,reduced_product_imag=z.imag,m0_CG_product=-1/math.sqrt(3),m0_amplitude_real=physical.real,m0_amplitude_imag=physical.imag,delta_drop=alpha*(s['energy']-t['energy']),first_step_outside_old_L1_norm2=float(first['outside_old_norm2'][i]),status='coherent_m0_two_step_through_old_L1_only; new_intermediate_complement_second_action_uncomputed'))
        for name,data in [('finite_N_identity_master',master),('projection_identity_master',projected),('newtarget_coverage_and_remainders',edge_rows),('mapped_original_gauge_lowering_links',mapped),('mapped_singlet_two_step_paths',paths)]:write_csv(out/(name+'.csv'),data)
        report=dict(status='finite_N_new_target_identity_and_mapped_descendant_join_pass',N=self.manifest['N'],original_state_count=len(master),projected_state_count=len(projected),angular_edge_count=len(self.edges),source_audit_sha=sha(self.root/'audit.json'),script_sha=sha(__file__),physical_parity_scope='explicit validated representative roles only; other measured parities remain raw segment exchange',two_step_scope='old intermediate subspace only; first-step complement quantified, continuation not fabricated',CFT_primary_certified=False,output_sha256={p.name:sha(p) for p in out.glob('*.csv')})
        (out/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='output_sha256'},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kk',required=True);p.add_argument('--output',required=True);p.add_argument('--atlas');p.add_argument('--smoke',action='store_true');a=p.parse_args();Identity(a.kk,a.smoke).run().write(a.output,a.atlas)
