#!/usr/bin/env python3
"""Independent full-array checks and paired timing ratios for fresh-process ABBA.
Usage: python compare_ab.py A1 B1 B2 A2 OUTPUT.json
Requires Python>=3.11 and NumPy. No SciPy or Julia deserialization.
"""
import hashlib,json,sys,tomllib
from pathlib import Path
import numpy as np
CHUNK=131072
BASE='5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b'
CAND='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'

def require(ok,message):
    if not ok: raise AssertionError(message)

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

class Run:
    def __init__(self,path):
        self.path=Path(path)
        self.identity=self.read('identity.toml');self.result=self.read('result.toml')
        self.exports=self.read('exports.toml')['arrays'];self.maps={}
        require(self.result['status']=='passed_internal_gates',f'{path}: internal gates not passed')
        variant=self.identity['variant']
        require(self.identity['package_sha256']==(BASE if variant=='baseline' else CAND),'Wrong package fingerprint')
        require(self.identity['comp_sha256']==('192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da' if variant=='baseline' else '93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600'),'Wrong per-variant CompOperator fingerprint')
        for name,meta in self.exports.items():
            p=self.path/meta['file'];require(meta['dtype']=='<f8' and meta['order']=='F','Raw encoding')
            require(p.stat().st_size==8*np.prod(meta['shape']),f'Wrong size {p}')
            require(digest(p)==meta['sha256'],f'SHA mismatch {p}')
            self.maps[name]=np.memmap(p,dtype='<f8',mode='r',shape=tuple(meta['shape']),order='F')
    def read(self,name):return tomllib.loads((self.path/name).read_text(encoding='utf-8-sig'))
    def arr(self,name):return self.maps[name]

def delta(a,b):
    require(a.shape==b.shape,'Array dimensions differ')
    err=ref=maximum=0.
    for start in range(0,a.shape[0],CHUNK):
        x=np.asarray(a[start:start+CHUNK]);y=np.asarray(b[start:start+CHUNK]);d=x-y
        err+=float(np.sum(d*d));ref+=float(np.sum(x*x));maximum=max(maximum,float(np.max(np.abs(d))))
    return {'absolute_norm':err**.5,'scaled_norm':(err/max(ref,1.))**.5,'maximum_element':maximum}

def cross(a,b):
    require(a.shape[0]==b.shape[0],'Basis dimensions differ')
    result=np.zeros((a.shape[1],b.shape[1]))
    for start in range(0,a.shape[0],CHUNK):result+=a[start:start+CHUNK].T@b[start:start+CHUNK]
    return result

def certify(run,target,solver):
    s=run.result['spectra'][target][solver];E=np.asarray(s['energies']);C=np.asarray(s['C2'])
    v=run.arr(f'{target}_{solver}_V');h=run.arr(f'{target}_{solver}_HV');c=run.arr(f'{target}_{solver}_CV')
    require(v.shape==h.shape==c.shape==(s['dim'],len(E)),'Spectrum matrix shape')
    hr=np.zeros(len(E));cr=np.zeros(len(E));norm=np.zeros(len(E));expect=np.zeros(len(E))
    for start in range(0,len(v),CHUNK):
        vv=v[start:start+CHUNK];hh=h[start:start+CHUNK];cc=c[start:start+CHUNK]
        hr+=np.sum((hh-vv*E)**2,axis=0);cr+=np.sum((cc-vv*C)**2,axis=0)
        norm+=np.sum(vv*vv,axis=0);expect+=np.sum(vv*cc,axis=0)
    hr=np.sqrt(hr);cr=np.sqrt(cr);orth=float(np.linalg.norm(cross(v,v)-np.eye(len(E))))
    require(float(np.max(hr))<=1e-7 and orth<=1e-7,'Exported H residual/orthogonality failure')
    require(np.max(np.abs(expect-C))<=1e-7,'Exported C2 expectation disagrees')
    require(np.max(np.abs(hr-np.asarray(s['H_residuals'])))<=1e-8,'H residual receipt disagrees')
    require(np.max(np.abs(cr-np.asarray(s['C2_residuals'])))<=1e-8,'C2 residual receipt disagrees')
    require(len(E)>=s['requested'],'Fewer Ritz states than requested')
    require(np.max(np.abs(norm-1))<=1e-7,'Ritz normalization failure')
    j=s['target_index']-1
    require(0<=j<len(E) and (j<len(E)-1 or len(E)==s['dim']),'Target not inside guarded window')
    require(abs(E[j]-run.result['frozen_anchors'][target]['energy'])<=1e-6,'Frozen anchor mismatch')
    require(np.max(cr[:j+1])<=1e-6 and np.max(np.abs(C[:j+1]-np.rint(C[:j+1])))<=1e-5,'Unresolved states below target')
    expected=3 if target=='current' else 0
    ids=np.where((np.abs(C-expected)<=1e-5)&(cr<=1e-6))[0]
    require(len(ids)>0 and ids[0]==j,'Wrong lowest-C2 anchor index')
    require(np.all(np.diff(E)>=0),'Unsorted energies')
    require(len(E)==s['dim'] or E[-1]-E[-2]>1e-6,'Open terminal eigenvalue cluster')
    return {'max_H_residual':float(hr.max()),'max_C2_residual':float(cr.max()),'target_C2_residual':float(cr[j]),'orthogonality':orth}

def spectrum_pair(a,b,target,solver):
    sa=a.result['spectra'][target][solver];sb=b.result['spectra'][target][solver]
    ea=np.asarray(sa['energies']);eb=np.asarray(sb['energies']);k=min(len(ea),len(eb))
    for field in ('requested','active_dimension','seed','workers'):
        require(sa[field]==sb[field],f'Unmatched solver policy {field}; eigen timing comparison invalid')
    de=float(np.max(np.abs(ea[:k]-eb[:k])));require(de<=1e-6,'A/B energies differ')
    ceiling=min(ea[-1],eb[-1])-1e-6
    ia=np.where(ea<ceiling)[0];ib=np.where(eb<ceiling)[0]
    require(len(ia)==len(ib)>0,'No common closed spectral window')
    va=a.arr(f'{target}_{solver}_V');vb=b.arr(f'{target}_{solver}_V')
    # Avoid materializing dimension x k matrices: cross entire small windows in row chunks.
    G=cross(va,vb)
    minimum=1.;clusters=[];begin=0
    while begin<len(ia):
        end=begin+1
        while end<len(ia) and ea[ia[end]]-ea[ia[end-1]]<=1e-6:end+=1
        aa=ia[begin:end];bb=ib[begin:end]
        singular=np.linalg.svd(G[np.ix_(aa,bb)],compute_uv=False)
        low=float(singular.min());minimum=min(minimum,low)
        require(low>=1-1e-7,'Phase-insensitive eigenspace mismatch')
        clusters.append({'count':len(aa),'energy':float(ea[aa[0]]),'min_overlap_singular_value':low});begin=end
    return {'maximum_energy_error':de,'compared_states':len(ia),'minimum_subspace_singular_value':minimum,'clusters':clusters}

def compare(a,b):
    for key in ('N','g','basis_sha256','source_run_sha256','repair_sha256','harness_sha256','julia_version','julia_threads','build_native','build_blas','action_workers','physics_files'):
        require(a.identity[key]==b.identity[key],f'Unmatched AB condition {key}')
    arrays={}
    core=lambda r:{n for n in r.exports if not n.startswith('cross')}
    require(core(a)==core(b),'Core export sets differ')
    for name in core(a):
        if name.endswith('_x'):
            require(a.exports[name]['sha256']==b.exports[name]['sha256'],'Random input vectors differ')
        if name.endswith(('_Hx','_Cx','_Gx')):
            d=delta(a.arr(name),b.arr(name));require(d['scaled_norm']<=1e-10,f'Full action mismatch {name}');arrays[name]=d
    spectral={f'{t}/{s}':spectrum_pair(a,b,t,s) for t in ('ground','current','stress') for s in ('locked','ordinary')}
    pa={r['label']:r for r in a.result['phases']};pb={r['label']:r for r in b.result['phases']}
    timing={}
    for label in pa.keys()&pb.keys():
        x=pa[label];y=pb[label]
        timing[label]={'baseline_wall':x['wall_seconds'],'candidate_wall':y['wall_seconds'],'speedup_A_over_B':x['wall_seconds']/y['wall_seconds'],'baseline_CPU':x['process_cpu_seconds'],'candidate_CPU':y['process_cpu_seconds'],'baseline_busy_cores':x.get('busy_cores'),'candidate_busy_cores':y.get('busy_cores'),'baseline_hwm_kib':x.get('hwm_after_kib'),'candidate_hwm_kib':y.get('hwm_after_kib')}
    return {'arrays':arrays,'spectra':spectral,'timings':timing}

def original_residuals(baseline,candidate):
    manifest_sha=digest(candidate.path/'exports.toml')
    reports=[r for r in baseline.result['cross_original'] if r['candidate_exports_sha256']==manifest_sha]
    require(bool(reports),'Missing original-baseline action on candidate Ritz vectors')
    report=reports[0];out={}
    require(report['candidate_identity_sha256']==digest(candidate.path/'identity.toml'),'Crosscheck candidate identity changed')
    for target in ('ground','current','stress'):
        for solver in ('locked','ordinary'):
            name=f'{target}_{solver}';meta=report['spectra'][name];spec=candidate.result['spectra'][target][solver]
            require(meta['candidate_V_sha256']==candidate.exports[name+'_V']['sha256'],'Wrong candidate Ritz inputs in original action')
            V=candidate.arr(name+'_V');H=baseline.arr(meta['prefix']+'_HV');C=baseline.arr(meta['prefix']+'_CV')
            E=np.asarray(spec['energies']);cas=np.asarray(spec['C2']);rh=np.zeros(len(E));rc=np.zeros(len(E))
            require(V.shape==H.shape==C.shape,'Original-action dimensions differ')
            for i in range(0,len(V),CHUNK):
                v=V[i:i+CHUNK];rh+=np.sum((H[i:i+CHUNK]-v*E)**2,axis=0);rc+=np.sum((C[i:i+CHUNK]-v*cas)**2,axis=0)
            rh=np.sqrt(rh);rc=np.sqrt(rc);j=spec['target_index']
            require(rh.max()<=1e-7 and rc[:j].max()<=1e-6,'Candidate Ritz vectors fail ORIGINAL baseline H/C2')
            out[name]={'maximum_original_H_residual':float(rh.max()),'maximum_lower_original_C2_residual':float(rc[:j].max())}
    return out

def main(argv):
    require(len(argv)==5,'Usage: compare_ab.py A1 B1 B2 A2 OUTPUT.json')
    a1,b1,b2,a2=[Run(p) for p in argv[:4]]
    require([r.identity['variant'] for r in (a1,b1,b2,a2)]==['baseline','candidate','candidate','baseline'],'Expected ABBA order')
    checks={str(r.path):{f'{t}/{s}':certify(r,t,s) for t in ('ground','current','stress') for s in ('locked','ordinary')} for r in (a1,b1,b2,a2)}
    for r in (a1,b1,b2,a2):
        for t in ('ground','current','stress'):
            for suffix in ('Hx','Cx'):
                d=delta(r.arr(f'cold_{t}_{suffix}'),r.arr(f'warm_{t}_{suffix}'));require(d['scaled_norm']<=1e-10,'Cold/warm rebuild action differs')
    original_checks={str(b.path):original_residuals(a2,b) for b in (b1,b2)}
    forward=compare(a1,b1);reverse=compare(a2,b2)
    # Repeated-process numerical determinism as well as both paired directions.
    compare(a1,b2);compare(a2,b1)
    speedups={key:{'forward':forward['timings'][key]['speedup_A_over_B'],'reverse':reverse['timings'][key]['speedup_A_over_B'],'both_directions_faster':forward['timings'][key]['speedup_A_over_B']>1 and reverse['timings'][key]['speedup_A_over_B']>1} for key in forward['timings'].keys()&reverse['timings'].keys()}
    build_accounting={}
    for r in (a1,b1,b2,a2):
        ps={p['label']:p for p in r.result['phases']};row={}
        for tag in ('cold','warm'):
            total=ps[tag+'_prepare_all']['wall_seconds']
            child=sum(p['wall_seconds'] for n,p in ps.items() if n==tag+'_terms' or n.startswith((tag+'_pair',tag+'_space_',tag+'_composite_')))
            row[tag]={'inclusive_prepare_wall':total,'sum_named_child_wall':child,'unassigned_wall':total-child,'note':'Unassigned includes wrapper/JIT/setup/logging costs, not attributed to segment construction'}
        build_accounting[str(r.path)]=row
    result={'status':'passed_independent_full_array_gates','N':a1.identity['N'],'g':a1.identity['g'],'runs':list(checks),'build_accounting':build_accounting,'certification':checks,'original_baseline_residual_checks':original_checks,'forward':forward,'reverse':reverse,'paired_speedups':speedups,'scope':'Matched targeted cold/warm full H/C2 assembly, spectra, and rank1 candidate action. Not complete N12 KK/OPE throughput.'}
    out=Path(argv[4]);require(not out.exists(),'Refusing to overwrite comparison');out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':result['status'],'N':result['N'],'paired_prepare_speedups':{k:v for k,v in speedups.items() if k in ('cold_prepare_all','warm_prepare_all')}}))

if __name__=='__main__':main(sys.argv[1:])
