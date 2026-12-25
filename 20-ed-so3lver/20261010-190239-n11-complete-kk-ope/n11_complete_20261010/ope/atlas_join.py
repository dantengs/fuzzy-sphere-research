"""Read-only N11 frozen-atlas identity join and finite-window Q†M Q contractions.

All indices are one based. Projected states are never assigned S-prime labels by
energy ordering. A small amplitude remains a measured value, never a filled zero.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, math
from pathlib import Path
import numpy as np

N, G = 11, 0.9753477137817606
PAIRS = ('s0_s0','s0_s1','s0_s2','s1_s1','s1_s2','s2_s2')
ANCHOR_SHA = '137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1'
THRESHOLDS = (.05,.1,.25,.5)
LOCK=json.loads((Path(__file__).parent/'frozen_input_identity.json').read_text())
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(p):
    with Path(p).open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def write_csv(p, rr):
    rr = list(rr)
    if not rr: return
    fields=list(dict.fromkeys(k for r in rr for k in r))
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rr)
def close(a,b,tol=1e-9):
    if not math.isfinite(a) or not math.isfinite(b) or abs(a-b)>tol: raise ValueError(f'mismatch {a} {b}')
def state_key(pair,L,digest,index): return f'N11:g{G}:Job2946:{pair}:L{L}:{digest}:{index}'

class Atlas:
    def __init__(self, root):
        self.root=Path(root);self.states={};self.matrices={};self.hashes={};self.parity={}
        expected={(p,r,li,lf) for p in PAIRS for r in range(5) for li in range(3) for lf in range(li,3) if abs(lf-li)<=r<=lf+li}
        paths=list((self.root/'edges').glob('*.csv'))
        if len(paths)!=84: raise ValueError(f'need all 84 edges, got {len(paths)}')
        count=0
        for p in paths:
            digest=sha(p);side=p.with_suffix(p.suffix+'.sha256')
            if not side.exists() or side.read_text().strip().split()[0]!=digest: raise ValueError(f'edge hash {p}')
            self.hashes[p.name]=digest;rr=rows(p);first=rr[0]
            pair=first['source_pair'];r,li,lf=(int(first[k]) for k in ('rank','source_L','target_L'))
            edge=(pair,r,li,lf)
            if edge not in expected: raise ValueError(f'duplicate or unexpected edge {edge}')
            expected.remove(edge)
            ns=max(int(x['source_index']) for x in rr);nt=max(int(x['target_index']) for x in rr)
            M=np.full((nt,ns),np.nan)
            for x in rr:
                if (x['source_pair'],x['target_pair'],int(x['rank']),int(x['source_L']),int(x['target_L']))!=(pair,pair,r,li,lf): raise ValueError('mixed edge')
                close(float(x['observable_radius_squared']),N)
                i,j=int(x['source_index']),int(x['target_index'])
                if i<1 or j<1: raise ValueError('nonpositive atlas index')
                if np.isfinite(M[j-1,i-1]): raise ValueError('duplicate matrix entry')
                M[j-1,i-1]=float(x['reduced_matrix_element'])
                for side,L,index in (('source',li,i),('target',lf,j)):
                    d=x[side+'_payload_sha256']
                    if d!=LOCK['original_blocks'][f'{pair}_L{L}']: raise ValueError('frozen payload digest')
                    s=dict(N=N,g=G,pair=pair,L=L,index=index,eig_sha=d,energy=float(x[side+'_energy']),C2=float(x[side+'_C2']),H_residual=float(x[side+'_H_residual']),C2_residual=float(x[side+'_C2_residual']),norm=float(x[side+'_norm']),state_key=state_key(pair,L,d,index))
                    if abs(s['norm']-1)>1e-6 or s['H_residual']>1e-6 or s['C2_residual']>1e-6: raise ValueError('original state residual gate')
                    key=(pair,L,index)
                    if key in self.states and self.states[key]!=s: raise ValueError('inconsistent state identity across edges')
                    self.states[key]=s
            if not np.isfinite(M).all() or len(rr)!=ns*nt: raise ValueError('missing/nonfinite matrix entries')
            if li==lf and np.max(abs(M-M.T))>1e-7: raise ValueError('equal-L Hermiticity')
            self.matrices[edge]=M;count+=len(rr)
        if expected or count!=141114 or len(self.states)!=739: raise ValueError('frozen coverage')
        for pair in ('s0_s0','s1_s1','s2_s2'):
            p=self.root/f'parity_n11_{pair}.csv'
            if p.with_suffix('.csv.sha256').read_text().strip()!=sha(p): raise ValueError('parity SHA')
            self.hashes[p.name]=sha(p)
            for x in rows(p):
                key=(pair,int(x['L']),int(x['index']));s=self.states[key]
                close(float(x['energy']),s['energy']);close(float(x['C2']),s['C2'])
                self.parity[key]=(float(x['exchange_expectation']),float(x['exchange_residual']))
        for (pair,r,li,lf),M in self.matrices.items():
            if pair not in ('s0_s0','s1_s1','s2_s2'): continue
            for j,i in np.ndindex(M.shape):
                ps,rs=self.parity[pair,li,i+1];pt,rt=self.parity[pair,lf,j+1]
                if max(rs,rt)<1e-6 and ps*pt>0 and abs(M[j,i])>1e-7: raise ValueError('raw exchange forbidden Gamma2')
        if self.states['s0_s0',0,1]['eig_sha']!=ANCHOR_SHA: raise ValueError('wrong anchor gauge')
    def block(self,pair,L): return [self.states[k] for k in sorted(self.states) if k[:2]==(pair,L)]

def regressions(atlas,anchors):
    anchors=Path(anchors);a=rows(anchors/'paper_phi_phi_J.csv')[0]
    M=atlas.matrices['s0_s0',0,0,0];R=atlas.matrices['s0_s0',2,0,2]
    norm=abs(M[1,0]);close(norm,float(a['density_normalization_R2_11']))
    if float(a['conjugacy_error'])>1e-7: raise ValueError('current conjugacy')
    values={'phi_phi_SO5_singlet_S':abs(M[4,1])/norm,'phi_phi_SO5_14_tensor_T':math.sqrt(5)/2*abs(M[2,1])/norm,'phi_phi_spacetime_stress':math.sqrt(15/8)*abs(R[1,1])/norm,'phi_phi_SO5_current_J':math.sqrt(3)*abs(float(a['amp_phi_to_J_rank1']))/norm}
    for rr in rows(anchors/'n11_four_paper_channels.csv'): close(values[rr['channel']],float(rr['finite_size_ope_estimate']),1e-10)
    close(float(a['f_phi_phi_T']),values['phi_phi_SO5_14_tensor_T'],1e-10)
    return norm, values, float(a['current_energy'])

def tower_row(context,s,amp,norm,factor,e0,scale,parity=None):
    value=factor*abs(amp)/norm
    out=dict(context=context,**s,delta=(s['energy']-e0)/scale,signed_amplitude_stored_gauge_real=float(np.real(amp)),signed_amplitude_stored_gauge_imag=float(np.imag(amp)),normalization=norm,CG_factor=factor,finite_N_magnitude=value,interpretation='finite_N_proxy; primary/descendant unresolved; not continuum CFT coefficient')
    if parity is not None: out.update(raw_exchange_expectation=parity[0],raw_exchange_residual=parity[1],physical_parity='unassigned_except_independently_validated_roles')
    for tol in (1e-8,1e-6,1e-4): out[f'coupling_nonzero_at_{tol}']=value>tol
    return out

def validate_export_manifest(folder):
    folder=Path(folder);path=folder/'audit.json'
    if not path.exists(): path=folder/'export_manifest.json'
    manifest=json.loads(path.read_text())
    if manifest['schema'] not in ('n11-job3043-independent-audit-v1','n11-complete-kk-export-v1') or manifest['status']!='numerical_pass_finite_window': raise ValueError('unaudited projection export')
    close(float(manifest['N']),N);close(float(manifest['g']),G)
    for field in ('run_payload_sha256','basis_payload_sha256'):
        if manifest[field]!=LOCK[field]: raise ValueError('projection source run/basis differs')
    for name in ('original_states.csv','projected_states.csv','projection_coefficients.csv'):
        if manifest['output_sha256'].get(name)!=sha(folder/name): raise ValueError('audited export digest mismatch '+name)
    for name,digest in manifest['output_sha256'].items():
        if Path(name).name!=name or sha(folder/name)!=digest: raise ValueError('export bundle digest mismatch '+name)
    return manifest

def load_projections(folder, atlas):
    validate_export_manifest(folder)
    folder=Path(folder);ss=rows(folder/'original_states.csv');seen=set();export_keys={}
    for s in ss:
        key=(s['pair'],int(s['L']),int(s['index']))
        if key not in atlas.states: continue # L3 target extension is separate provenance.
        a=atlas.states[key]
        if key in seen or s['eig_sha']!=a['eig_sha']: raise ValueError('KK/atlas duplicate or gauge mismatch')
        seen.add(key);export_keys[key]=s['state_key'];close(float(s['N']),N);close(float(s['g']),G)
        if s['run_sha']!=LOCK['run_payload_sha256']: raise ValueError('original state run identity')
        close(float(s['energy']),a['energy']);close(float(s['C2']),a['C2'])
    if len(seen)!=739: raise ValueError('KK original state table must bind all 739 states')
    pp=rows(folder/'projected_states.csv');cc=rows(folder/'projection_coefficients.csv');byid={}
    for s in pp:
        pid=s['projection_id']
        if pid in byid: raise ValueError('duplicate projection id')
        pair,L=s['pair'],int(s['L']);original=atlas.block(pair,L)
        if not original: continue
        if s['source_eig_sha']!=original[0]['eig_sha']: raise ValueError('projected source gauge')
        byid[pid]=(s,np.zeros(len(original),dtype=complex),set())
    for c in cc:
        if c['projection_id'] not in byid: raise ValueError('orphan projection coefficient')
        s,q,used=byid[c['projection_id']];i=int(c['source_index'])
        if c['pair']!=s['pair'] or int(c['L'])!=int(s['L']) or int(c['mode'])!=int(s['mode']) or i in used: raise ValueError('coefficient state mismatch')
        if i<1 or i>len(q): raise ValueError('projection index out of range')
        a=atlas.states[s['pair'],int(s['L']),i]
        if c['source_state_key']!=export_keys[s['pair'],int(s['L']),i]: raise ValueError('coefficient key differs from exact original-state identity')
        close(float(c['C2']),float(s['C2']),1e-5)
        q[i-1]=complex(float(c['real']),float(c['imag']));used.add(i)
    groups={}
    for pid,(s,q,used) in byid.items():
        if not used or not np.isfinite(q).all(): raise ValueError('missing/nonfinite Q')
        close(float(np.vdot(q,q).real),1,1e-7)
        original=atlas.block(s['pair'],int(s['L']));E=np.array([a['energy'] for a in original]);C=np.array([a['C2'] for a in original])
        close(float(np.vdot(q,E*q).real),float(s['energy']),1e-7)
        close(float(np.linalg.norm((E-float(s['energy']))*q)),float(s['Hmixres']),1e-7)
        if np.linalg.norm((C-float(s['C2']))*q)>1e-5: raise ValueError('Q mixes C2')
        groups.setdefault((s['pair'],int(s['L']),float(s['threshold'])),[]).append((s,q))
    for group in groups.values():
        Q=np.column_stack([q for s,q in group])
        if np.max(abs(Q.conj().T@Q-np.eye(Q.shape[1])))>1e-7: raise ValueError('Q not orthonormal')
    return groups

def project(atlas, folder, e0,scale,out):
    groups=load_projections(folder,atlas);rr=[];rankings=[];matrices=[]
    for threshold in sorted({k[2] for k in groups}):
        group=groups.get(('s0_s0',0,threshold),[])
        if not group: continue
        def anchor(index,C2):
            candidates=[(s,q) for s,q in group if abs(float(s['C2'])-C2)<1e-5]
            if not candidates: raise ValueError('projected normalization anchor absent')
            s,q=max(candidates,key=lambda item:abs(item[1][index-1]))
            if abs(q[index-1])**2<.5: raise ValueError('normalization anchor not identifiable')
            return s,q
        vs,v=anchor(1,0);ps,p=anchor(2,2);M=atlas.matrices['s0_s0',0,0,0];norm=abs(np.vdot(p,M@v))
        if norm<1e-10: raise ValueError('zero projected normalization')
        Q=np.column_stack([q for s,q in group]);small=Q.conj().T@M@Q
        for j,(sj,qj) in enumerate(group):
            for i,(si,qi) in enumerate(group): matrices.append(dict(threshold=threshold,bra_projection_id=si['projection_id'],ket_projection_id=sj['projection_id'],real=small[i,j].real,imag=small[i,j].imag))
        for L,factors in ((0,{0:1.,5:math.sqrt(5)/2}),(2,{0:math.sqrt(15/8)})):
            for s,q in groups.get(('s0_s0',L,threshold),[]):
                c2=round(float(s['C2']))
                if c2 not in factors: continue
                B=atlas.matrices['s0_s0',L,0,L]
                amp=np.vdot(q,B@p)
                st=dict(state_key=s['projection_id'],pair='s0_s0',L=L,C2=c2,energy=float(s['energy']),threshold=threshold,Hmixres=float(s['Hmixres']),K2_expectation=float(s['K2_expectation']),KK_status=s['status'],is_identity_anchor=s['projection_id']==vs['projection_id'],anchor_overlap2=float(abs(q[0])**2) if L==0 else '',H_mixing_delta=float(s['Hmixres'])/scale)
                row=tower_row(f'projected_t{threshold}',st,amp,norm,factors[c2],e0,scale)
                row['identity_status']='finite_window_KK_candidate' if st['H_mixing_delta']<=.05 else 'H_mixing_residual_limited_unassigned'
                rr.append(row)
        scalar=[r for r in rr if r.get('threshold')==threshold and r['L']==0 and r['C2']==0 and not r['is_identity_anchor']]
        for cutoff in (1e-8,1e-6,1e-4):
            eligible=sorted([r for r in scalar if r['H_mixing_delta']<=.05 and r['finite_N_magnitude']>cutoff],key=lambda r:r['energy'])
            for rank,r in enumerate(eligible,1): rankings.append(dict(threshold=threshold,coupling_cutoff=cutoff,conditional_nonzero_scalar_candidate_rank=rank,state_key=r['state_key'],delta=r['delta'],finite_N_magnitude=r['finite_N_magnitude'],status='conditional_saved_window_ranking_not_Sprime_identity'))
    write_csv(out/'projected_towers.csv',rr);write_csv(out/'conditional_nonzero_scalar_ranking.csv',rankings);write_csv(out/'projected_gamma2_matrix.csv',matrices)
    manifest=Path(folder)/'audit.json'
    if not manifest.exists(): manifest=Path(folder)/'export_manifest.json'
    return dict(projected_tower_rows=len(rr),thresholds=sorted({k[2] for k in groups}),spin2_projected_thresholds=sorted({k[2] for k in groups if k[:2]==('s0_s0',2)}),projection_hashes={p.name:sha(p) for p in Path(folder).glob('*.csv')},projection_manifest_sha=sha(manifest))

def run(args):
    out=Path(args.output)
    if out.exists(): raise ValueError('output must be new; preserve previous evidence')
    atlas=Atlas(args.atlas);norm,checks,ej=regressions(atlas,args.anchors)
    e0=atlas.states['s0_s0',0,1]['energy'];scale=(ej-e0)/2;out.mkdir(parents=True)
    originals=[]
    for k,s in sorted(atlas.states.items()):
        ss=s.copy();par=atlas.parity.get(k)
        if par: ss.update(raw_exchange_expectation=par[0],raw_exchange_residual=par[1])
        originals.append(ss)
    write_csv(out/'original_states.csv',originals)
    rr=[]
    for L,factors in ((0,{0:1.,5:math.sqrt(5)/2}),(2,{0:math.sqrt(15/8)})):
        M=atlas.matrices['s0_s0',L,0,L]
        for s in atlas.block('s0_s0',L):
            c2=round(s['C2'])
            if c2 in factors: rr.append(tower_row('raw_saved_window',s,M[s['index']-1,1],norm,factors[c2],e0,scale,atlas.parity.get(('s0_s0',L,s['index']))))
    write_csv(out/'raw_phi_phi_towers.csv',rr)
    report=dict(N=N,g=G,status='atlas_source_and_four_anchor_regression_pass; higher_primary_identity_pending',atlas_edges=84,atlas_entries=141114,original_states=739,normalization=norm,four_anchor_values=checks,raw_tower_rows=len(rr),raw_singlet_scalar_count=sum(r['L']==0 and abs(r['C2'])<1e-5 for r in rr),highest_raw_singlet_delta=max(r['delta'] for r in rr if r['L']==0 and abs(r['C2'])<1e-5),atlas_hashes=atlas.hashes,script_sha=sha(__file__),missing=['Complete spin2 KK requires L3 targets and its audited Q','Higher current tower needs half-integer rank1 matrix: integer atlas does not cover it','High SSS/STT/TTT need distinct inserted-operator matrix edges; anchor-only measurements cannot project','Full image norms absent in Gamma2 atlas: no claim about captured fraction or external window closure','S-prime/S-double-prime identity requires descendant and mixing audit, including zero-coupling primaries'])
    report['input_lock_sha']=sha(Path(__file__).parent/'frozen_input_identity.json')
    report['anchor_source_hashes']={p.name:sha(p) for p in Path(args.anchors).glob('*.csv')}
    if args.kk:
        report.update(project(atlas,args.kk,e0,scale,out))
        if report['spin2_projected_thresholds']==list(THRESHOLDS):report['missing'].remove('Complete spin2 KK requires L3 targets and its audited Q')
    (out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ('atlas_hashes','projection_hashes')},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--atlas',required=True);p.add_argument('--anchors',required=True);p.add_argument('--kk');p.add_argument('--output',required=True);run(p.parse_args())
