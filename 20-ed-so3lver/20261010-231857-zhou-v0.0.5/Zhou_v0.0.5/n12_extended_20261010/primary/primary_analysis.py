"""Finite-N primary/descendant evidence from immutable reduced matrix exports.

No eigensystems or D-dimensional vectors are loaded. Low K2 is never promoted
to CFT certification. The optional extended directory is produced by the OPE job.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,math,os,time,tomllib
from pathlib import Path
import numpy as np

GSTAR=1.0092383457693275
RUN12='a25fe3e3b399cf8c5e5deaf1eec52b56d4c52fecd2e255f268a9f171215f83fb'
GENERATOR='e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a'
THRESHOLDS=(.05,.1,.25,.5)

def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024**2),b''):h.update(chunk)
    return h.hexdigest()
def require(ok,reason):
    if not ok:raise ValueError(reason)
def read_rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def matrix(p,shape):
    a=np.zeros(shape,complex);seen=set()
    for r in read_rows(p):
        ij=(int(r['row'])-1,int(r['column'])-1)
        require(ij not in seen and 0<=ij[0]<shape[0] and 0<=ij[1]<shape[1],'Bad matrix coordinate '+str(p))
        seen.add(ij);a[ij]=complex(float(r['real']),float(r['imag']))
    require(len(seen)==a.size and np.isfinite(a).all(),'Incomplete/nonfinite matrix '+str(p))
    return a
def finite_json(x):
    if isinstance(x,dict):return {str(k):finite_json(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [finite_json(v) for v in x]
    if isinstance(x,np.ndarray):return finite_json(x.tolist())
    if isinstance(x,(np.integer,)):return int(x)
    if isinstance(x,(float,np.floating)):return float(x) if math.isfinite(x) else None
    if isinstance(x,(np.bool_,)):return bool(x)
    return x
def save_json(p,value):
    data=json.dumps(finite_json(value),indent=2,sort_keys=True,allow_nan=False)+'\n';p=Path(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():require(p.read_text(encoding='utf-8')==data,'Refusing changed output '+str(p))
    else:
        tmp=p.with_suffix(p.suffix+'.pending');tmp.write_text(data,encoding='utf-8');os.replace(tmp,p)
def save_csv(p,rows):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader()
        for r in rows:w.writerow({k:json.dumps(finite_json(v),ensure_ascii=False) if isinstance(v,(dict,list,tuple)) else v for k,v in r.items()})

class Analysis:
    def __init__(self,post,current,N,g,audit=None):
        self.post=Path(post);self.current=Path(current);self.N=N;self.g=g
        self.inputs={};self.audit_map={};self.catalog={};self.edges=[];self.known={};self.gram={};self.measured_sources=set();self.extension=None
        self.cal=self.toml(self.post/'calibration.toml')
        require(self.cal['N']==N and self.cal['g']==g,'Calibration N/g mismatch')
        require(g==(GSTAR if N==12 else .95),'Wrong accepted/test coupling')
        if N==12:require(self.cal['source_run_sha']==RUN12,'Wrong Job3101 source run')
        self.c=np.asarray(self.cal['coefficients'],float);require(self.c.shape==(2,) and np.isfinite(self.c).all(),'Invalid coefficients')
        self.alpha=float(self.cal['alpha_current']);self.E0=float(self.cal['vacuum_energy'])
        require(self.alpha>0 and abs(self.alpha-2/(self.cal['current_energy']-self.E0))<1e-12,'Energy calibration mismatch')
        if audit:
            p=Path(audit);d=json.loads(p.read_text(encoding='utf-8'));self.inputs[str(p.resolve())]=digest(p)
            require(d['N']==N and d['g']==g and d['status']=='numerical_pass_finite_window_not_CFT','Prior audit mismatch')
            for original,sha in d['input_sha256'].items():
                self.audit_map[str(Path(original).resolve())]=sha
                for tag,base in (('full_post/',self.post),('current_kk/',self.current)):
                    if tag in original:self.audit_map[str((base/original.split(tag,1)[1]).resolve())]=sha
        self.track(self.post/'calibration.toml')
        for d in sorted((self.post/'exports').glob('kk_L*_L*')):self.load_edge(d,'00')
        for l in (0,1,2):self.load_edge(self.current/'exports'/f'L1_to_L{l}','01')
        require(len(self.catalog)==7,'Expected seven original angular/subgroup blocks')
        if N==12:require(sum(len(x['E']) for x in self.catalog.values())==177,'Wrong full Job3101 inventory')
        self.original_source_count=len(self.measured_sources)
        self.finalize_graph()
    def track(self,p):
        p=Path(p);require(p.is_file(),'Missing input '+str(p));h=digest(p);key=str(p.resolve())
        if key in self.audit_map:require(h==self.audit_map[key],'Prior audited input changed '+key)
        self.inputs[key]=h
    def toml(self,p):
        self.track(p);return tomllib.loads(Path(p).read_text(encoding='utf-8'))
    def states(self,p):
        self.track(p);rows=read_rows(p)
        E=np.asarray([float(r['energy']) for r in rows]);C=np.asarray([float(r['C2']) for r in rows])
        require(len(E)>0 and np.isfinite(E).all() and np.isfinite(C).all() and np.all(np.diff(E)>=0),'Invalid spectrum labels')
        require(np.max(abs(C-np.rint(C)))<=1e-5,'Unresolved Casimir labels')
        return E,np.rint(C).astype(int)
    def register(self,key,E,C,sha,dim):
        if key in self.catalog:
            old=self.catalog[key];require(old['sha']==sha and np.array_equal(old['E'],E) and np.array_equal(old['C'],C),'Mixed basis/spectrum identity '+str(key))
        else:self.catalog[key]=dict(E=E,C=C,sha=sha,dim=int(dim),complete=len(E)==dim)
    def load_edge(self,d,sector,extended=False):
        meta=self.toml(d/'identity.toml')
        require(meta['N']==self.N and meta['g']==self.g,'Edge N/g differs')
        require(meta.get('generator_sha',meta.get('generator_sha256'))==GENERATOR,'Generator convention differs')
        require(meta.get('source_run_sha',meta.get('source_run_sha256'))==self.cal['source_run_sha'],'Edge source run differs')
        li=int(meta.get('source_L',1));lf=int(meta.get('target_L',meta.get('lf',-1)))
        if 'source_L' not in meta and 'kk_L' in d.name:li=int(d.name.split('_')[1][1:])
        se,sc=self.states(d/'source_states.csv');te,tc=self.states(d/'target_states.csv')
        si=meta.get('source_selected_indices',meta.get('source_original_indices',list(range(1,len(se)+1))))
        ti=meta.get('target_selected_indices',meta.get('target_original_indices',list(range(1,len(te)+1))))
        require(len(si)==len(se) and len(set(si))==len(si) and len(ti)==len(te),'Bad original-index mapping')
        for side,key,en,ca,ids in (('source',(sector,li),se,sc,si),('target',(sector,lf),te,tc,ti)):
            full=d/(side+'_full_states.csv')
            if full.exists():E,C=self.states(full);self.register(key,E,C,meta[side+'_sha'],meta[side+'_dim'])
            elif key not in self.catalog:
                require(ids==list(range(1,len(en)+1)),'Cannot infer full inventory from a subset')
                self.register(key,en,ca,meta[side+'_sha'],meta[side+'_dim'])
            cat=self.catalog[key]
            require(cat['sha']==meta[side+'_sha'] and np.array_equal(en,cat['E'][np.asarray(ids)-1]) and np.array_equal(ca,cat['C'][np.asarray(ids)-1]),'Payload/index/energy map differs')
        ms=[]
        for p in (1,2):
            path=d/f'candidate{p}.csv';self.track(path);ms.append(matrix(path,(len(te),len(se))))
        gp=d/'image_gram.csv';self.track(gp);G=np.zeros((len(se),2,2));seen=set()
        for r in read_rows(gp):
            j,p,q=int(r['source_index'])-1,int(r.get('candidate_p',r.get('p')))-1,int(r.get('candidate_q',r.get('q')))-1
            require((j,p,q) not in seen and 0<=j<len(se) and 0<=p<2 and 0<=q<2,'Invalid Gram index')
            seen.add((j,p,q));G[j,p,q]=float(r['value'])
        require(len(seen)==G.size and np.isfinite(G).all(),'Incomplete image Gram')
        for gram in G:
            require(np.linalg.norm(gram-gram.T)<=1e-10*max(1,np.linalg.norm(gram)),'Nonsymmetric full-image Gram')
            require(np.linalg.eigvalsh(gram).min()>=-1e-10*max(1,np.linalg.norm(gram)),'Full-image Gram is not PSD')
        atol=float(meta.get('strict_lowering_energy_atol',max(1e-8,10*(meta.get('source_max_h',0)+meta.get('target_max_h',0)))))
        edge=dict(sector=sector,li=li,lf=lf,si=list(map(int,si)),ti=list(map(int,ti)),M=np.asarray(ms),G=G,atol=atol,dir=str(d),extended=extended)
        self.edges.append(edge)
        for j,s in enumerate(si):
            key=(sector,li,int(s));self.measured_sources.add(key)
            if (key,lf) in self.gram:require(np.allclose(self.gram[(key,lf)],G[j],atol=1e-9,rtol=1e-7),'Duplicate full Gram differs')
            self.gram[(key,lf)]=G[j]
        return edge
    def finalize_graph(self):
        self.known={};self.edge_atol={}
        for e in self.edges:
            pair=(e['sector'],e['li'],e['lf']);self.edge_atol[pair]=max(e['atol'],self.edge_atol.get(pair,0))
            for j,s in enumerate(e['si']):
                for i,t in enumerate(e['ti']):
                    src=(e['sector'],e['li'],s);dst=(e['sector'],e['lf'],t);v=e['M'][:,i,j]
                    self.add(src,dst,v,'direct')
                    f=(-1)**(e['lf']-e['li'])*math.sqrt((2*e['lf']+1)/(2*e['li']+1))
                    self.add(dst,src,f*v.conj(),'reduced_Hermitian_inference')
    def add(self,s,t,v,origin):
        if (s,t) in self.known:
            prior=self.known[(s,t)]
            require(np.linalg.norm(prior[0]-v)<1e-7,'Direct/reverse matrix convention mismatch')
            if origin=='direct':self.known[(s,t)]=(v,origin)
        else:self.known[(s,t)]=(v,origin)
    def extend(self,root):
        root=Path(root)
        summary=self.toml(root/'summary.toml');receipt=root/'independent_verification.json';self.track(receipt)
        proof=json.loads(receipt.read_text(encoding='utf-8'))
        require(summary['status']=='extended_finite_N_matrices_and_unassigned_towers_complete','Extended calculation is incomplete')
        require(proof['status']=='passed_independent_extended_matrix_replay','Extended independent verifier did not pass')
        verifier=Path(__file__).resolve().parent.parent/'ope'/'verify_extended.py'
        require(proof['verifier_sha256']==digest(verifier),'Extended verifier source changed')
        require(isinstance(proof.get('artifact_sha256'),dict) and proof['artifact_sha256'],'Extended verifier lacks post-verification artifact binding')
        for relative,h in proof['artifact_sha256'].items():
            artifact=(root/relative).resolve();require(artifact.is_relative_to(root.resolve()),'Artifact path escapes extension root')
            self.audit_map[str(artifact)]=h
            self.track(artifact);require(self.inputs[str(artifact)]==h,'Verified extended artifact changed '+relative)
        for d in (summary,proof):require(d['N']==self.N and d['g']==self.g and d['source_run_sha']==self.cal['source_run_sha'],'Extended source identity mismatch')
        require(proof['summary_sha256']==digest(root/'summary.toml'),'Extended summary changed after verification')
        require(summary['calibration_receipt_sha']==digest(self.post/'calibration.toml'),'Extended calibration receipt differs')
        require(summary['normalization_receipt_sha']==digest(self.post/'normalization.toml'),'Extended normalization differs')
        require(self.toml(root/'calibration.toml')==self.cal,'Extended coefficients/calibration changed')
        require(summary['generator_sha']==GENERATOR,'Extended generator differs')
        self.extension=root
        for name in ('kk_L0_L1','kk_L1_L0'):
            d=root/'exports'/name
            require(d.is_dir(),'Missing required extended edge '+str(d));self.load_edge(d,'00',True)
        self.finalize_graph()
        for p in self.inputs:
            path=Path(p)
            if path.is_relative_to(root.resolve()) and path.suffix in ('.csv','.toml'):
                require(path.relative_to(root.resolve()).as_posix() in proof['artifact_sha256'],'Consumed extended artifact was not independently bound')
    def annotated_ope(self,raw,chains):
        if self.extension is None:return []
        path=self.extension/'phi_phi_scalar_tower.csv';self.track(path)
        source=[r for r in read_rows(path) if r['context']=='raw_full_saved']
        catalog=self.catalog[('00',0)];evidence={r['state']:r for r in raw};chain={r['state']:r for r in chains}
        scalar_ids=np.flatnonzero(catalog['C']==0)+1;Sindex=int(scalar_ids[1])
        Srow=next(r for r in source if r['state_key']==catalog['sha']+':'+str(Sindex));den=float(Srow['absolute_amplitude'])
        require(den>1e-12,'Cannot compare level2 OPE with vanishing S anchor')
        result=[]
        for r in source:
            payload,index=r['state_key'].rsplit(':',1);index=int(index);s=('00',0,index);key=self.key(s)
            require(payload==catalog['sha'] and int(r['C2'])==self.C(s) and abs(float(r['energy'])-self.E(s))<1e-9,'OPE/raw-state identity mismatch')
            row={**r,'primary_state_key':key,'primary_evidence_status':evidence[key]['status'],
                 'lowering_complete':evidence[key]['lowering_complete'],'raw_K2':evidence[key]['raw_K2'],
                 'physical_parity':'unmeasured; a small OPE is not a parity eigenvalue',
                 'numerically_small_raw_OPE':float(r['finite_N_magnitude'])<1e-8}
            if key in chain:
                ratio=float(r['absolute_amplitude'])/den;pred=chain[key]['predicted_Gamma0_ratio_to_S']
                row.update(measured_Gamma0_ratio_to_S=ratio,level2_pure_phi_CFT_ratio_prediction=pred,
                           ratio_to_level2_prediction=ratio/pred if pred and pred>0 else None,
                           level2_K2_ratio=chain[key]['level2_K2_ratio'],two_step_chains=chain[key]['measured_two_step_chains'],
                           CFT_ratio_assumption='Normalized P^2 S, pure scalar phi insertion, identical scalar external phi; finite-N check only, not an enforced identity.')
            result.append(row)
        return result
    def E(self,s):return float(self.catalog[s[:2]]['E'][s[2]-1])
    def C(self,s):return int(self.catalog[s[:2]]['C'][s[2]-1])
    def delta(self,s):return self.alpha*(self.E(s)-self.E0)
    @staticmethod
    def key(s):return f's{s[0][0]}_s{s[0][1]}_L{s[1]}_i{s[2]}'
    @staticmethod
    def angular(s):return [1] if s[1]==0 else [s[1]-1,s[1],s[1]+1]
    def lower_data(self,s):
        known=[];missing=[];guard=True
        for lf in self.angular(s):
            k=(s[0],lf)
            if k not in self.catalog:missing.append(dict(L=lf,reason='angular_spectrum_absent'));guard=False;continue
            cat=self.catalog[k];tol=max(1e-8,self.edge_atol.get((s[0],s[1],lf),1e-8),self.edge_atol.get((s[0],lf,s[1]),1e-8))
            if not cat['complete'] and cat['E'][-1]<=self.E(s)+tol:
                guard=False;missing.append(dict(L=lf,reason='global_energy_frontier_too_low'))
            for i,(en,c2) in enumerate(zip(cat['E'],cat['C']),1):
                if c2!=self.C(s) or en>=self.E(s)-tol:continue
                t=(s[0],lf,i)
                if (s,t) not in self.known:missing.append(dict(L=lf,index=i,reason='lowering_matrix_element_absent'))
                else:
                    v,origin=self.known[(s,t)];w=(2*lf+1)/(2*s[1]+1)
                    known.append((t,v,w,origin))
        return known,guard and not missing,missing
    def perturbations(self):
        e=next(e for e in self.edges if e['sector']=='00' and e['li']==0 and e['lf']==1)
        j=e['si'].index(int(self.cal['singlet_index']));i=e['ti'].index(int(self.cal['descendant_index']))
        a=e['M'][:,i,j].real.copy();a*=np.sign(a[np.argmax(abs(a))]);direction=np.array([-a[1],a[0]])
        direction/=np.linalg.norm(direction);scale=np.linalg.norm(self.c)
        return [(eps,self.c+eps*scale*direction) for eps in (-.01,-.001,0.,.001,.01)]
    def raw(self):
        rows=[];links=[];pert=self.perturbations()
        for block,cat in sorted(self.catalog.items()):
            for index in range(1,len(cat['E'])+1):
                s=(*block,index);data,closed,missing=self.lower_data(s)
                strengths=[];cancellation=0.;contrib=0.
                for t,v,w,origin in data:
                    amp=self.c@v;weight=w*abs(amp)**2;strengths.append((t,weight))
                    contrib+=w*(abs(self.c[0]*v[0])+abs(self.c[1]*v[1]))**2
                    if weight>1e-12:
                        gap=self.delta(s)-self.delta(t)
                        links.append(dict(source=self.key(s),target=self.key(t),C2=self.C(s),weight=weight,
                            delta_gap=gap,unit_gap_error=gap-1,origin=origin,source_lowering_complete=closed))
                k=sum(x[1] for x in strengths);cancellation=math.sqrt(contrib/max(k,1e-30))
                ward=math.sqrt(sum(w*(self.delta(s)-self.delta(t)-1)**2 for t,w in strengths)/k) if k>1e-12 else None
                unit=sum(w for t,w in strengths if abs(self.delta(s)-self.delta(t)-1)<=.2)/k if k>1e-12 else None
                ks=[sum(w*abs(c@v)**2 for _,v,w,_ in data) for _,c in pert]
                total=equal=captured=roundoff=all_lower=cross_c2=gram_absolute=0.;spectral_complete=closed;negative_correction=missing_correction=0.
                full_image=all((s,l) in self.gram for l in self.angular(s))
                if full_image:
                    for l in self.angular(s):
                        G=self.gram[(s,l)];terms=np.outer(self.c,self.c)*G;factor=(2*l+1)/(2*s[1]+1)
                        total+=factor*float(np.sum(terms.astype(np.longdouble)));roundoff+=factor*64*np.finfo(float).eps*np.sum(abs(terms))
                        gram_absolute+=factor*float(np.sum(abs(terms)))
                        atol=max(1e-8,self.edge_atol.get((s[0],s[1],l),1e-8))
                        for i,en in enumerate(self.catalog[(s[0],l)]['E'],1):
                            if en<=self.E(s)+atol and (s,(s[0],l,i)) not in self.known:spectral_complete=False
                        for (ss,t),(v,_) in self.known.items():
                            if ss!=s or t[1]!=l:continue
                            q=factor*abs(self.c@v)**2;captured+=q
                            if self.C(t)!=self.C(s):cross_c2+=q
                            if abs(self.E(t)-self.E(s))<=atol:equal+=q
                            elif self.E(t)<self.E(s)-atol:all_lower+=q
                    require(total>=-max(1e-8,roundoff),'Calibrated full Gram is materially negative')
                    negative_correction=max(-total,0.)
                    total=max(total,0.)
                    require(captured<=total+max(roundoff,1e-7*max(total,1.)),'Captured spectral norm materially exceeds full-image Gram')
                    require(cross_c2<=1e-6*max(1,total),'Calibrated generator has material captured cross-C2 leakage')
                    missing_correction=max(captured-total,0.)
                trace=total-equal-2*all_lower if full_image and spectral_complete else None
                status='unresolved_incomplete_lowering'
                if k>.5:status='lowering_active_family_unresolved'
                elif closed and max(ks)<=.1:status='robust_low_lowering_candidate_not_CFT_certified'
                elif closed and k<=.25:status='low_lowering_sensitive_or_threshold_dependent'
                elif closed:status='unresolved_intermediate_lowering'
                if s==('00',0,1):status='vacuum_reference'
                rows.append(dict(state=self.key(s),sector=s[0],L=s[1],original_index=index,payload_sha256=cat['sha'],energy=self.E(s),Delta=self.delta(s),C2=self.C(s),
                    raw_K2=k if closed else None,known_lowering_norm2_bound=k,lowering_complete=closed,missing=missing,
                    status=status,lowering_Ward_rms_detuning=ward,unit_step_fraction_0p2=unit,
                    lowering_fraction_scope='complete_lowering' if closed else 'known_partial_lowering_only',
                    amplitude_cancellation_condition=cancellation,calibration_direction_sensitivity_K2=ks,
                    full_image_Gram_available=full_image,full_Lambda_norm2=total if full_image else None,
                    spectral_split_complete=spectral_complete if full_image else False,captured_cross_C2_norm2=cross_c2 if full_image else None,
                    captured_equal_energy_norm2=equal if full_image else None,uncaptured_image_norm2=max(total-captured,0.) if full_image else None,
                    inferred_P_norm2_minus_K_norm2=trace,conformal_trace_prediction=6*self.delta(s),
                    conformal_trace_defect_absolute=trace-6*self.delta(s) if trace is not None else None,
                    conformal_trace_relative_defect=(trace-6*self.delta(s))/(6*abs(self.delta(s))) if trace is not None and abs(self.delta(s))>1e-12 else None,
                    full_image_Gram_cancellation_condition=gram_absolute/max(total,1e-30) if full_image else None,
                    image_Gram_contraction_roundoff_bound=roundoff if full_image else None,
                    tiny_negative_full_norm_correction=negative_correction,tiny_negative_missing_norm_correction=missing_correction,
                    physical_parity='unmeasured'))
        lookup={r['state']:r for r in rows}
        for r in rows:
            outgoing=[x for x in links if x['source']==r['state']];outgoing.sort(key=lambda x:-x['weight'])
            r['strongest_lowering_links']=outgoing[:3]
            if r['lowering_complete'] and r['known_lowering_norm2_bound']>.5 and r['unit_step_fraction_0p2'] is not None and r['unit_step_fraction_0p2']>=.7:
                r['status']='finite_N_descendant_link_supported_not_CFT_certified'
        return rows,links
    def modes(self,extended=False):
        groups={}
        for s in self.measured_sources:
            if not self.lower_data(s)[1]:continue
            groups.setdefault((s[0],s[1],self.C(s)),[]).append(s)
        rows=[];spectra=[]
        for group,states in sorted(groups.items()):
            states=sorted(states,key=lambda s:s[2]);targets=sorted({t for s in states for t,_,_,_ in self.lower_data(s)[0]})
            D=np.asarray([self.delta(s) for s in states]);K=np.zeros((len(targets),len(states)),complex)
            for j,s in enumerate(states):
                for t,v,w,_ in self.lower_data(s)[0]:K[targets.index(t),j]=math.sqrt(w)*(self.c@v)
            B=K.conj().T@K;vals,U=np.linalg.eigh(B);comm=D[:,None]*B-B*D[None,:]
            dt=np.asarray([self.delta(t) for t in targets]);W=(dt[:,None]-D[None,:]+1)*K
            spectra.append(dict(sector=group[0],L=group[1],C2=group[2],source_indices=[s[2] for s in states],K2_eigenvalues=vals,
                D_K2_commutator_norm=float(np.linalg.norm(comm)),D_K2_commutator_relative=float(np.linalg.norm(comm)/max(np.linalg.norm(B),1e-15))))
            for threshold in THRESHOLDS:
                Q=U[:,vals<=threshold]
                if not Q.shape[1]:continue
                energy,V=np.linalg.eigh(Q.conj().T@(D[:,None]*Q));Q=Q@V
                for j,delta in enumerate(energy):
                    q=Q[:,j];weights=abs(q)**2;k=float(np.vdot(q,B@q).real);variance=float(np.linalg.norm((D-delta)*q))
                    dominant=int(np.argmax(weights));support=[states[i][2] for i in range(len(states)) if weights[i]>.01]
                    isolated=variance<=.05 and weights[dominant]>=.8
                    rows.append(dict(sector=group[0],L=group[1],C2=group[2],threshold=threshold,mode=j+1,Delta=float(delta),
                        K2=k,energy_mixing_residual_Delta=variance,dominant_state=self.key(states[dominant]),dominant_weight=float(weights[dominant]),
                        source_original_indices=[s[2] for s in states],coefficients_real=q.real.tolist(),coefficients_imag=q.imag.tolist(),
                        support_above_1percent=support,lowering_Ward_absolute=float(np.linalg.norm(W@q)),
                        status='energy_aligned_low_K2_mode_not_primary_certification' if isolated else 'low_K2_energy_mixed_mode_unresolved',
                        full_norm_Ward_status='not_evaluated_missing_cross_source_image_Gram'))
        return rows,spectra
    def scalar_chains(self,raw,links):
        L0=self.catalog[('00',0)];singlets=[i+1 for i,c in enumerate(L0['C']) if c==0]
        require(len(singlets)>=2,'Missing scalar S reference')
        S=('00',0,singlets[1]);delta=self.delta(S);h=delta-.5
        output=[]
        for index in singlets[2:]:
            state=self.key(('00',0,index));record=next(r for r in raw if r['state']==state)
            first=[l for l in links if l['source']==state and l['target'].startswith('s0_s0_L1_')]
            chains=[]
            for step in first:
                back=next((l for l in links if l['source']==step['target'] and l['target']==self.key(S)),None)
                if back:chains.append(dict(intermediate=step['target'],first_weight=step['weight'],second_weight=back['weight'],
                    first_gap=step['delta_gap'],second_gap=back['delta_gap'],first_origin=step['origin'],second_origin=back['origin']))
            k=record['raw_K2'];prediction=4*h
            output.append(dict(state=state,status=record['status'],energy=record['energy'],Delta=record['Delta'],
                raw_K2=k,known_lowering_norm2_bound=record['known_lowering_norm2_bound'],lowering_complete=record['lowering_complete'],
                S_reference=self.key(S),Delta_S=delta,level2_energy_gap=record['Delta']-delta,level2_energy_detuning=record['Delta']-delta-2,
                level2_scalar_K2_prediction=prediction,level2_K2_ratio=k/prediction if k is not None else None,
                predicted_Gamma0_ratio_to_S=abs(delta*(delta-1))/math.sqrt(24*delta*h) if h>0 else None,
                measured_two_step_chains=chains,
                name='higher scalar energy label only; S-prime/S-double-prime assignment withheld'))
        return output
    def run(self,output,extended=None):
        old_modes,old_spectra=self.modes();old_raw,old_links=self.raw()
        if extended:self.extend(extended)
        raw,links=self.raw();modes,spectra=self.modes();chains=self.scalar_chains(raw,links);annotations=self.annotated_ope(raw,chains)
        out=Path(output)
        save_csv(out/'raw_state_evidence.csv',raw);save_csv(out/'lowering_links.csv',links);save_csv(out/'KK_mode_evidence.csv',modes)
        save_json(out/'raw_state_evidence.json',raw);save_json(out/'scalar_chains.json',chains);save_json(out/'KK_channel_diagnostics.json',spectra)
        save_json(out/'original_KK_mode_evidence.json',old_modes)
        if annotations:save_csv(out/'annotated_raw_scalar_OPE.csv',annotations);save_json(out/'annotated_raw_scalar_OPE.json',annotations)
        retained=[r for r in old_modes if r['threshold']==.25]
        summary=dict(schema='finite-N-primary-evidence-v1',status='analysis_complete_not_CFT_certification',N=self.N,g=self.g,
            source_run_sha=self.cal['source_run_sha'],input_sha256=self.inputs,analysis_sha256=digest(__file__),
            full_saved_integer_states=sum(len(v['E']) for v in self.catalog.values()),original_KK_sources=self.original_source_count,
            original_retained_KK_modes_at_0p25=len(retained),original_energy_mixed_modes_at_0p25=sum(r['energy_mixing_residual_Delta']>.05 or r['dominant_weight']<.8 for r in retained),
            extended_input_consumed=bool(extended),annotated_raw_OPE_rows=len(annotations),raw_lowering_complete_count=sum(r['lowering_complete'] for r in raw),
            classification_counts={s:sum(r['status']==s for r in raw) for s in sorted({r['status'] for r in raw})},
            scalar_chains=chains,calibration=dict(coefficients=self.c.tolist(),alpha=self.alpha,vacuum_leakage=self.cal['vacuum_leakage'],
                calibrated_descendant_gap_error=self.cal['descendant_gap_error'],perturbation_relative_parameters=[x[0] for x in self.perturbations()],
                sensitivity_scope='Direction orthogonal to the S-to-descendant calibration constraint; diagnostic variations, not statistical error bars'),
            criteria=dict(K2_thresholds=THRESHOLDS,raw_robust_low_K2=.1,large_lowering=.5,unit_step_band_Delta=.2,
                descendant_unit_step_fraction=.7,mode_energy_mixing_residual_Delta=.05,mode_dominant_weight=.8),
            limits=['All labels are finite-N evidence for the calibrated generator, not CFT primary certification.',
                'Casimir matching alone does not resolve representation aliases or repeated irreps; no cross-block duplicate merger is performed.',
                'Large calibration coefficients and vacuum leakage are generator/finite-N uncertainties, not solely truncation effects.',
                'Full-image norms use individual-state image Grams. No off-diagonal full-image Gram is fabricated for mixed Q vectors.',
                'Higher L1 full K2 is unresolved when L2 frontier is too low; measured L1-to-L0 branches remain usable.',
                'Physical parity is unmeasured; raw segment exchange is not substituted for spacetime parity.',
                'No state is named S-prime or S-double-prime solely by energy rank; no new eigensolver or D-vector action is performed.'],
            resource_scope='Small CSV/TOML matrices only; expected below 1 GiB; no checkpoint payload deserialization')
        save_json(out/'summary.json',summary);return summary

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--post',type=Path,required=True);p.add_argument('--current',type=Path,required=True)
    p.add_argument('--audit',type=Path,required=True);p.add_argument('--extended',type=Path);p.add_argument('--require-extended',action='store_true')
    p.add_argument('--output',type=Path,required=True);p.add_argument('--N',type=int,default=12);p.add_argument('--g',type=float,default=GSTAR)
    p.add_argument('--lowN-test',action='store_true');a=p.parse_args()
    require(a.N==12 or (a.lowN_test and a.N in (4,6) and a.g==.95),'Explicit low-N test required')
    require(not a.require_extended or a.extended is not None,'Production requires completed extended OPE exports')
    require(not a.output.exists(),'Use a fresh immutable analysis output directory')
    start=time.monotonic();analysis=Analysis(a.post,a.current,a.N,a.g,a.audit);r=analysis.run(a.output,a.extended)
    print(json.dumps(dict(status=r['status'],N=a.N,full_states=r['full_saved_integer_states'],old_modes=r['original_retained_KK_modes_at_0p25'],
                         lowering_complete=r['raw_lowering_complete_count'],wall_seconds=time.monotonic()-start)))
if __name__=='__main__':main()
