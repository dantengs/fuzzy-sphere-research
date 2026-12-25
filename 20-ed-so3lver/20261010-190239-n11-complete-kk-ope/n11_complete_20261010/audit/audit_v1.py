"""Independent NumPy audit of historical scalar/spin-one v1 KK checkpoints.

Only small exported matrices are read. Checkpoint hashes are verified by the
read-only Julia adapter. Original eigensolver/orthogonality audit remains a
prerequisite, rather than a claim made by this replay.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, math
from pathlib import Path
import numpy as np

PAIRS=[(a,b) for a in range(3) for b in range(a,3)]
RUN_SHA='3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2'
BASIS_SHA='1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5'
SPECTRUM='/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40'
PINS={
 'KKProjection.jl':'6ee19972207cd67880ed685084aa730a3d8387284edf21a08cf5b624ba83868f',
 'ZhouGenerator.jl':'e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a',
 'run_zhou_kk.jl':'731b85e968cd4cf995a914add5c51e9d69ef1eb0b3fa4356dcb8593a5180169f',
 'run_zhou_spin1_kk.jl':'1f06bae4e762256760095837dec6659e5df74e883a664eabb4624a730e1d8c34',
 'comp_operator.jl':'192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da',
 'seg_operator.jl':'a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6',
 'raw_spectrum_h.tsv':'11a66591e78fd557a48d4892784ce1afb02f7019ab753449226328dab5b8f70b'}
def need(ok,msg):
    if not bool(ok): raise ValueError(msg)
def near(a,b,msg,atol=1e-8,rtol=1e-8):
    a,b=np.asarray(a),np.asarray(b)
    need(a.shape==b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and np.allclose(a,b,atol=atol,rtol=rtol),msg)
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple,np.ndarray)):return [clean(v) for v in x]
    if isinstance(x,(float,np.floating)):return float(x) if math.isfinite(x) else None
    if isinstance(x,np.integer):return int(x)
    if isinstance(x,np.bool_):return bool(x)
    return x
def save_json(path,value):path.write_text(json.dumps(clean(value),indent=2,allow_nan=False)+'\n',encoding='utf-8')
def save_csv(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in rows:w.writerow({k:json.dumps(clean(v)) if isinstance(v,(list,dict,tuple,np.ndarray)) else v for k,v in r.items()})
def array(d,key):
    a=np.asarray(d[key],float);need(np.isfinite(a).all(),'Nonfinite '+key);return a
def solve_projection(K2,E,threshold):
    K2=np.asarray(K2);E=np.asarray(E)
    near(K2,K2.T,'K2 Hermiticity')
    vals,vecs=np.linalg.eigh(K2);need(vals.min()>=-1e-8,'K2 positivity')
    keep=vals<=threshold
    if not keep.any():return dict(k2_values=vals,Q=np.zeros((len(E),0)),energies=np.array([]),residuals=np.array([]))
    q=vecs[:,keep];en,u=np.linalg.eigh(q.T@(E[:,None]*q));q=q@u
    for col in range(q.shape[1]):
        if q[np.argmax(abs(q[:,col])),col]<0:q[:,col]*=-1
    return dict(k2_values=vals,Q=q,energies=en,residuals=np.linalg.norm(E[:,None]*q-q*en,axis=0))
def check_gram(d,coeff):
    A,B=array(d,'overlap_density'),array(d,'overlap_pair');G=array(d,'image_gram')
    ns,nt=len(d['source_energy']),len(d['target_energy'])
    need(A.shape==B.shape==(nt,ns) and G.shape==(ns,2,2),'Edge/Gram shape')
    near(G,G.transpose(0,2,1),'Gram Hermiticity',atol=1e-10,rtol=0)
    need(np.linalg.eigvalsh(G).min()>=-1e-10,'Gram positivity')
    for p,M in enumerate((A,B)):
        need(np.all(np.sum(M*M,axis=0)<=G[:,p,p]+1e-8*np.maximum(1,G[:,p,p])),'Candidate image capture')
    M=coeff[0]*A+coeff[1]*B;exact=np.einsum('i,sij,j->s',coeff,G,coeff);cap=np.sum(M*M,axis=0)
    need(np.all(exact>=-1e-8),'Negative combined image norm')
    need(np.all(cap<=exact+1e-8*np.maximum(1,exact)),'Combined image capture')
    return M,exact,cap

class Audit:
    def __init__(self,data):
        self.d=data;self.blocks={};self.edges={};self.states=[];self.frontiers=[];self.projections=[];self.qrows=[];self.modes=[];self.links=[];self.coverage=[]
        self.s=data['scalar_summary'];self.v=data['spin1_summary'];self.c=array(self.s,'generator_coefficients')
        self.N=data['N'];self.run=None
    def identities(self):
        d,s,v=self.d,self.s,self.v
        need(d['schema']=='historical-kk-v1-export-v1' and self.N==11,'Export N/schema')
        need(s['schema']=='zhou-kk-summary-v1' and v['schema']=='zhou-kk-spin1-summary-v1' and s['N']==v['N']==11,'Summary N/schema')
        need(s['spectrum_root']==v['spectrum_root']==d['spectrum_root'],'Summary source root')
        need(d['spectrum_root']==SPECTRUM,'Frozen spectrum path')
        need(d['run_payload_sha256']==RUN_SHA and d['basis_payload_sha256']==BASIS_SHA,'Frozen run/basis SHA')
        need(d['exporter_sha256']==hashlib.sha256(Path(__file__).with_name('export_v1.jl').read_bytes()).hexdigest(),'Exporter source SHA')
        need(d['source_sha256']==PINS,'Frozen source pins differ')
        need(v['generator_sha']==PINS['ZhouGenerator.jl'],'Generator SHA')
        near(v['generator_coefficients'],self.c,'Shared calibration',atol=0,rtol=0)
        near(v['weights'],[1/3,1,5/3],'CG weights',atol=0,rtol=0)
        need(v['source_l']==1 and v['target_l']==[0,1,2],'Angular identity')
        shas=d['checkpoint_sha256']; matches=[h for p,h in shas.items() if p.endswith('/scalar_l0/summary.ckpt/payload.jls')]
        need(shas.get(SPECTRUM+'/run.ckpt/payload.jls')==RUN_SHA and shas.get(SPECTRUM+'/segment_spaces.ckpt/payload.jls')==BASIS_SHA,'Run/basis checkpoint map binding')
        need(all(len(h)==64 and all(c in '0123456789abcdef' for c in h) for h in shas.values()),'Malformed checkpoint digest')
        need(matches==[v['scalar_summary_sha']],'Scalar summary SHA binding')
        need(len(d['blocks'])==18 and len(d['edges'])==24 and len(shas)==64,'Expected 18 blocks, 24 edges, 64 checked payloads')
        expected={str(p) for p in PAIRS}
        need(set(s['channels'])==set(v['channels'])==expected,'Summary six-pair coverage')
        for b in d['blocks']:
            key=(b['a'],b['b'],b['L']);diag=b['diagnostics'];meta=diag['meta'];run=meta['run'];rows=diag['rows']
            need(key not in self.blocks and key in [(a,c,l) for a,c in PAIRS for l in range(3)],'Duplicate/bad block')
            need((meta['si'],meta['sj'],meta['l'])==key and meta['check_h'] is True,'Block metadata')
            need(b['key']==f's{b["a"]}_s{b["b"]}_L{b["L"]}','Block textual key')
            prefix=SPECTRUM+'/blocks/'+b['key']
            need(shas.get(prefix+'/eig.ckpt/payload.jls')==b['eig_sha'] and prefix+'/result_h.ckpt/payload.jls' in shas,'Block checkpoint map binding')
            need(run['nm']==11 and run['g']==.9753477137817606,'Model N/g')
            need(run['nev']==40 and run['lmax']==2 and run['source_sha']=='f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8' and run['package_sha']=='5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b' and run['runner_sha']=='83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf','Frozen run source/package/runner')
            if self.run is None:self.run=run
            need(run==self.run,'Mixed frozen run')
            E=np.array([r['energy'] for r in rows]);C=np.array([r['c2'] for r in rows]);n=len(E)
            need(n>=2 and n<=diag['dim'] and np.isfinite(E).all() and (np.diff(E)>=0).all(),'Invalid energy inventory')
            near(C,np.rint(C),'Unresolved C2',atol=1e-5,rtol=0)
            for i,r in enumerate(rows,1):
                need((r['si'],r['sj'],r['l'])==key and 0<=r['rh']<=1e-6 and 0<=r['rc']<=1e-6 and abs(r['norm']-1)<=1e-6,'State residual/norm/identity')
                state_key=f"{d['run_payload_sha256']}|11|{run['g']:.17g}|{b['a']}|{b['b']}|{b['L']}|{b['eig_sha']}|{i}"
                self.states.append(dict(N=11,g=run['g'],run_sha=d['run_payload_sha256'],pair=f"s{b['a']}_s{b['b']}",sA=b['a'],sB=b['b'],L=b['L'],eig_sha=b['eig_sha'],index=i,energy=r['energy'],C2=r['c2'],H_residual=r['rh'],C2_residual=r['rc'],norm=r['norm'],state_key=state_key))
            b.update(E=E,C=np.rint(C).astype(int));self.blocks[key]=b
            for c2 in sorted(set(b['C'])):
                ids=np.flatnonzero(b['C']==c2)
                self.frontiers.append(dict(pair=f"s{b['a']}_s{b['b']}",L=b['L'],C2=int(c2),eig_sha=b['eig_sha'],dim=diag['dim'],saved_count=n,C2_count=len(ids),C2_ceiling=max(E[ids]),global_ceiling=E[-1],terminal_gap=E[-1]-E[-2],full_hilbert_window=n==diag['dim'],max_H_residual=max(r['rh'] for r in rows),max_C2_residual=max(r['rc'] for r in rows)))
        need(len(self.states)==739,'739-state frozen inventory')
        self.state_map={(r['sA'],r['sB'],r['L'],r['index']):r for r in self.states}
        for e in d['edges']:
            p=e['data'];a,b,li,lf=p['a'],p['b'],e['source_L'],e['target_L'];key=(a,b,li,lf)
            need(key not in self.edges and (li,lf) in [(0,1),(1,0),(1,1),(1,2)],'Edge uniqueness/coverage')
            need(p['schema']==('zhou-kk-pair-v1' if li==0 else 'zhou-kk-spin1-component-v1') and p['N']==11 and p['generator_sha']==PINS['ZhouGenerator.jl'] and p['spectrum_meta']==self.run,'Edge provenance')
            for side,l in [('source',li),('target',lf)]:
                bb=self.blocks[(a,b,l)];need(p[side+'_eig_sha']==bb['eig_sha'],'Edge eig SHA')
                near(p[side+'_energy'],bb['E'],'Indexed energy',atol=0,rtol=0)
                near(p[side+'_c2'],[r['c2'] for r in bb['diagnostics']['rows']],'Indexed C2',atol=0,rtol=0)
                if li==1:
                    near(p[side+'_max_h'],max(r['rh'] for r in bb['diagnostics']['rows']),'Cached H residual',atol=0,rtol=0)
                    near(p[side+'_max_c2'],max(r['rc'] for r in bb['diagnostics']['rows']),'Cached C2 residual',atol=0,rtol=0)
            e['M'],e['exact'],e['cap']=check_gram(p,self.c);self.edges[key]=e
        for a,b in PAIRS:
            for field in ['overlap_density','overlap_pair']:
                near(array(self.edges[a,b,1,0]['data'],field),-np.sqrt(3)*array(self.edges[a,b,0,1]['data'],field).T,'Signed L1/L0 conjugacy',atol=1e-8,rtol=0)
                M=array(self.edges[a,b,1,1]['data'],field);near(M,M.T,'L1 Hermiticity',atol=1e-8,rtol=0)
    def calibration(self):
        p=self.edges[0,0,0,1]['data'];se=array(p,'source_energy');te=array(p,'target_energy');sc=array(p,'source_c2');tc=array(p,'target_c2')
        sing=np.flatnonzero(abs(sc)<1e-5);vac,s=sorted(sing,key=lambda i:se[i])[:2];tgt=np.flatnonzero(abs(tc)<1e-5)
        j=self.edges[0,1,0,1]['data'];je=array(j,'target_energy');jc=array(j,'target_c2');current=je[abs(jc-3)<1e-5].min()
        E0=se[vac];alpha=2/(current-E0);delta=alpha*(se[s]-E0);t=tgt[np.argmin(abs(te[tgt]-(se[s]+1/alpha)))];amps=np.array([p['overlap_density'][t][s],p['overlap_pair'][t][s]])
        phase=np.sign(amps[np.argmax(abs(amps))]);need(phase!=0,'Zero calibration');cal=amps*phase;target=np.sqrt(2*delta)
        G=array(p,'image_gram')[vac];val,vec=np.linalg.eigh(G);scale=max(abs(val).max(),np.finfo(float).eps);null=abs(val)<=1e-11*scale
        # Production clips Gram roundoff before fitting; preserve that convention.
        G=vec@np.diag(np.maximum(val,0))@vec.T
        if null.any() and np.linalg.norm(vec[:,null].T@cal)>1e-11*max(np.linalg.norm(cal),1):direction=vec[:,null]@(vec[:,null].T@cal)
        else:direction=np.linalg.pinv(G,rcond=1e-11)@cal
        coeff=target*direction/(cal@direction);near(coeff,self.c,'Vacuum/S derivative calibration',atol=1e-7,rtol=1e-8)
        f=self.s['calibration'];need([f['vacuum_index'],f['singlet_index'],f['descendant_index']]==[vac+1,s+1,t+1],'Calibration indices')
        for k,x in [('alpha',alpha),('delta_s',delta),('vacuum_energy',E0),('singlet_energy',se[s]),('descendant_energy',te[t])]:near(f[k],x,'Calibration '+k)
        near(f['fit']['coefficients'],self.c,'Fit coefficients');near(f['fit']['leakage'],self.c@G@self.c,'Vacuum leakage',atol=1e-7,rtol=1e-7)
        near(f['fit']['calibration_error'],cal@self.c-target,'Fit residual',atol=1e-8,rtol=0)
        self.cal=dict(N=11,g=self.run['g'],coefficients=self.c,alpha=alpha,vacuum_energy=E0,current_energy=current,delta_s=delta,phase=int(phase),vacuum_index=vac+1,singlet_index=s+1,descendant_index=t+1,leakage=self.c@G@self.c,calibration_error=cal@self.c-target)
    def project(self,thresholds=(.05,.1,.25,.5)):
        for a,b in PAIRS:
            pair=f's{a}_s{b}'
            for li in (0,1):
                base=self.blocks[a,b,li];E,C=base['E'],base['C'];targets=[1] if li==0 else [0,1,2];weights=[3.] if li==0 else [1/3,1.,5/3]
                old={ch['c2']:ch for ch in (self.s if li==0 else self.v)['channels'][str((a,b))]}
                for c2 in sorted(set(C)):
                    allsrc=np.flatnonzero(C==c2);tids=[np.flatnonzero(self.blocks[a,b,lf]['C']==c2) for lf in targets];missing=[lf for lf,ids in zip(targets,tids) if not len(ids)]
                    cov=dict(pair=pair,L=li,C2=int(c2),all_source_indices=(allsrc+1).tolist(),missing_target_L=missing)
                    if missing:
                        cov.update(status='missing_L1_C2_target' if li==0 else 'missing_angular_or_C2_target',source_indices=[],target_ceiling=None)
                        need(c2 in old and old[c2]['status']==cov['status'],'Historical missing-target status');self.coverage.append(cov);continue
                    ceiling=min(max(self.blocks[a,b,lf]['E'][ids]) for lf,ids in zip(targets,tids));src=allsrc[E[allsrc]<ceiling-1e-8]
                    cov.update(source_indices=(src+1).tolist(),excluded_source_indices=(np.setdiff1d(allsrc,src)+1).tolist(),target_ceiling=ceiling)
                    if not len(src):
                        cov['status']='no_closed_source_energy_window';self.coverage.append(cov)
                        need(li==0 and c2 not in old or li==1 and old[c2]['status']==cov['status'],'Historical empty closure status');continue
                    K2=np.zeros((len(src),len(src)));captures=[];leaks=[]
                    for lf,ids,w in zip(targets,tids,weights):
                        ed=self.edges[a,b,li,lf];T=self.blocks[a,b,lf]['E'];M=ed['M'][np.ix_(ids,src)];K=M*(T[ids,None]<E[src][None,:]-1e-10);K2+=w*(K.T@K)
                        exact=ed['exact'][src];cap=np.sum(M*M,axis=0);need(np.all(cap<=exact+1e-8*np.maximum(1,exact)),'C2 image capture')
                        leak=np.maximum(exact-cap,0);leaks.append(dict(target_L=lf,source_indices=(src+1).tolist(),exact_image_norm2=exact,captured_norm2=cap,missing_window_norm2=leak))
                        captures.extend((cap[exact>1e-14]/exact[exact>1e-14]).tolist())
                    cov.update(status='projected_saved_window_only' if li==0 else 'projected_three_target_saved_window_only',closure_margin=ceiling-max(E[src]),minimum_C2_capture=min(captures) if captures else None,image_norms=leaks)
                    self.coverage.append(cov)
                    for threshold in thresholds:
                        sol=solve_projection(K2,E[src],threshold);Q=sol['Q']
                        if threshold==.25:
                            ch=old[c2];res=ch.get('result');historical_vals=ch.get('k2_values') if res is None else res['k2_values'];near(historical_vals,sol['k2_values'],'Historical K2 spectrum',atol=1e-7)
                            if Q.shape[1]:
                                need(ch['status']==cov['status'],'Historical projected status');need(ch.get('source_indices',ch.get('source_ids'))==(src+1).tolist(),'Historical source indices')
                                near(res['k2_matrix'],K2,'Historical K2 matrix',atol=1e-7)
                                oldq=array(res,'projected_coefficients');near(oldq.T@oldq,np.eye(Q.shape[1]),'Historical Q orthogonality')
                                near(oldq@oldq.T,Q@Q.T,'Historical low-K2 projector',atol=2e-7)
                                near(res['projected_energies'],sol['energies'],'Historical mixed energies',atol=1e-7)
                                near(oldq.T@(E[src,None]*oldq),np.diag(sol['energies']),'Historical projected H',atol=1e-7)
                                near(res['energy_residuals'],np.linalg.norm(E[src,None]*oldq-oldq*sol['energies'],axis=0),'Historical Hmix residual',atol=1e-7)
                                near(res['closure_margin'],cov['closure_margin'],'Historical closure margin')
                                Q=oldq # Keep historical gauge for OPE, after projector/energy checks.
                            else:need(ch['status']=='no_mode_below_threshold','Historical no-low-mode status')
                        record=dict(pair=pair,L=li,C2=int(c2),threshold=threshold,source_indices=(src+1).tolist(),source_eig_sha=base['eig_sha'],Q=Q,k2_matrix=K2,k2_values=sol['k2_values'],energies=sol['energies'],energy_residuals=sol['residuals'],target_ceiling=ceiling,status=cov['status'] if Q.shape[1] else 'no_mode_below_threshold')
                        self.projections.append(record)
                        for j,en in enumerate(sol['energies']):
                            pid=f'{pair}_L{li}_C2{c2}_t{threshold:g}_m{j+1}';residual=np.linalg.norm(E[src]*Q[:,j]-en*Q[:,j]);k2=Q[:,j]@K2@Q[:,j]
                            self.modes.append(dict(projection_id=pid,pair=pair,L=li,C2=int(c2),mode=j+1,threshold=threshold,energy=en,delta=self.cal['alpha']*(en-self.cal['vacuum_energy']),Hmixres=residual,K2_expectation=k2,status=record['status'],source_eig_sha=base['eig_sha']))
                            for row,i in enumerate(src):self.qrows.append(dict(projection_id=pid,pair=pair,L=li,C2=int(c2),mode=j+1,source_index=i+1,source_state_key=self.state_map[a,b,li,i+1]['state_key'],real=Q[row,j],imag=0.))
        # Full signed reduced links (all source/target indices, including nonlowering), for descendant and OPE audits.
        for (a,b,li,lf),ed in self.edges.items():
            S,T=self.blocks[a,b,li],self.blocks[a,b,lf];w=3. if li==0 else [1/3,1,5/3][lf]
            for t in range(len(T['E'])):
                for s in range(len(S['E'])):
                    self.links.append(dict(pair=f's{a}_s{b}',source_L=li,target_L=lf,source_index=s+1,target_index=t+1,source_eig_sha=S['eig_sha'],target_eig_sha=T['eig_sha'],amplitude=ed['M'][t,s],weight=w,same_C2=S['C'][s]==T['C'][t],strictly_lowering=T['E'][t]<S['E'][s]-1e-10))
    def run_audit(self):self.identities();self.calibration();self.project();return self
    def write(self,out,inputfile):
        need(not out.exists(),'Refusing overwrite audit output');out.mkdir(parents=True)
        for name,rows in [('original_states',self.states),('frontier',self.frontiers),('projected_states',self.modes),('projection_coefficients',self.qrows),('generator_links',self.links),('channel_coverage',self.coverage)]:save_csv(out/(name+'.csv'),rows)
        save_json(out/'projections.json',self.projections);save_json(out/'calibration.json',self.cal)
        report=dict(schema='n11-job3043-independent-audit-v1',status='numerical_pass_finite_window',N=11,g=self.run['g'],original_state_count=len(self.states),edge_count=len(self.edges),mode_count_all_thresholds=len(self.modes),thresholds=[.05,.1,.25,.5],source_run=self.run,run_payload_sha256=self.d['run_payload_sha256'],basis_payload_sha256=self.d['basis_payload_sha256'],source_sha256=self.d['source_sha256'],checkpoint_sha256=self.d['checkpoint_sha256'],input_export_sha256=hashlib.sha256(inputfile.read_bytes()).hexdigest(),exporter_sha256=self.d['exporter_sha256'],verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),limitations=['Original eigensolver residuals/norms rechecked from saved diagnostic rows; eigenvector orthogonality and H actions not recomputed.','Source eigenvector payload SHA is streamed and bound to each edge; frozen Job2946 eigensolver audit remains prerequisite.','No L2 source generator action is present.','Same C2 may alias SO(5) irreps.','Closure uses historical per-C2 saved ceilings; global finite saved window and terminal gaps are exported; no complete Hilbert or CFT primary claim.','Full image Gram stores diagonal source norms only; offdiagonal mixed-Q image leakage cannot be reconstructed.'])
        report['output_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()};save_json(out/'audit.json',report)
        print(json.dumps({k:report[k] for k in ['status','original_state_count','edge_count','mode_count_all_thresholds']}))
def main():
    p=argparse.ArgumentParser();p.add_argument('export',type=Path);p.add_argument('output',type=Path);args=p.parse_args()
    d=json.loads(args.export.read_text(encoding='utf-8-sig'));Audit(d).run_audit().write(args.output,args.export)
if __name__=='__main__':main()
