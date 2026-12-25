"""Read-only NumPy replay of the downloaded N11 small-array evidence.
Does not import the production numerical implementation or run Julia/H/C2.
"""
import csv
import hashlib
import json
import math
import tomllib
import sys
from collections import Counter
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2] / 'n11_cpu_opt_20261010'
DATA = ROOT / 'receipts/final_3270'
OUT = Path(__file__).with_name('numerical_review.json')
RUN = '3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2'
BASIS = '1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5'
CODE = '62e1607f3e624a7b2942408e1649d4c3b7585cadca4b07176442dee8bca5ae62'
PACKAGE = '673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
PAIRS = [(a,b) for a in range(3) for b in range(a,3)]
THRESHOLDS = (.05,.1,.25,.5)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024**2),b''):h.update(block)
    return h.hexdigest()


def read(path):
    p=Path(path)
    return json.loads(p.read_text()) if p.suffix=='.json' else tomllib.loads(p.read_text())


def rows(path):
    with Path(path).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))


metrics={}
def near(label,a,b,atol=1e-7,rtol=0):
    a,b=np.asarray(a),np.asarray(b)
    need(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all(),label+' arrays')
    err=float(np.max(abs(a-b),initial=0));scale=float(max(np.max(abs(a),initial=0),np.max(abs(b),initial=0)))
    need(err<=atol+rtol*scale,label+f' mismatch {err}')
    metrics[label]=max(metrics.get(label,0),err)
    return err


def bundle(folder):
    r=read(folder/'audit.json')
    for name,digest in r['output_sha256'].items():
        need(Path(name).name==name and sha(folder/name)==digest,'Audited output digest '+name)
    return r


def main():
    need(not OUT.exists() or '--refresh-owned-report' in sys.argv,'Preserve previous review')
    ex=read(DATA/'audit/full_export-3270.json');profile=read(DATA/'production/profile.continuation-3270.toml')
    expected_files={p.relative_to(DATA/'production/code').as_posix():sha(p) for p in (DATA/'production/code').rglob('*.jl')}
    tree=hashlib.sha256('\n'.join(k+':'+v for k,v in sorted(expected_files.items())).encode()).hexdigest()
    code=hashlib.sha256((tree+'|import='+sha(DATA/'migration/CheckpointImport.jl')).encode()).hexdigest()
    need(code==CODE==ex['code_sha'] and tree==ex['code_tree_sha'] and expected_files==ex['code_files_sha256'],'Producer code identity')
    need(ex['import_helper_sha']==sha(DATA/'migration/CheckpointImport.jl'),'Import helper hash')
    need(profile==ex['profile'] and ex['profile_sha']==sha(DATA/'production/profile.continuation-3270.toml'),'Profile identity')
    need(ex['N']==profile['N']==11 and ex['g']==profile['g']==.9753477137817606,'N11 physical parameters')
    need(ex['run_payload_sha256']==RUN and ex['basis_payload_sha256']==BASIS,'Run/basis pins')
    need(hashlib.sha256(ex['semantic_canonical_toml'].encode()).hexdigest()==ex['semantic_sha'],'Semantic text hash')
    need(tomllib.loads(ex['semantic_canonical_toml'])==ex['semantic_identity'],'Semantic table binding')
    manifest=read(DATA/'migration/frozen_source_manifest.toml')
    need(sha(DATA/'migration/frozen_source_manifest.toml')==profile['source_manifest_sha'],'Source manifest pin')
    need(len(manifest['sha256'])==56,'56 original source pins')
    srcroot=profile['source_root'].rstrip('/');outroot=profile['output_root'].rstrip('/')
    h=ex['checkpoint_sha256'];need(len(h)==123 and len(ex['metadata_index_sha256'])==24,'Checkpoint inventory')
    for path,digest in h.items():
        need(len(digest)==64 and all(c in '0123456789abcdef' for c in digest),'Malformed digest')
        if path.startswith(srcroot+'/'):need(manifest['sha256'][path[len(srcroot)+1:]]==digest,'Original source payload pin')
    need(sorted(map(tuple,ex['selected_pairs']))==PAIRS,'All six ordered pairs')
    legacy=bundle(DATA/'audit/results_final');audit=bundle(DATA/'audit/full_results-3270')
    need(audit['input_export_sha256']==sha(DATA/'audit/full_export-3270.json') and audit['code_sha256']==code,'Audit input/producer identity')
    need(audit['verifier_sha256']==sha(DATA/'audit/audit_new.py') and ex['exporter_sha256']==sha(DATA/'audit/export_new_kk.jl'),'Audit/exporter code')
    need(legacy['run_payload_sha256']==RUN and legacy['basis_payload_sha256']==BASIS,'Historical audit source')
    old={(int(r['sA']),int(r['sB']),int(r['L']),int(r['index'])):r for r in rows(DATA/'audit/results_final/original_states.csv')}
    newtable={(int(r['sA']),int(r['sB']),int(r['L']),int(r['index'])):r for r in rows(DATA/'audit/full_results-3270/original_states.csv')}
    need(len(old)==len(newtable)==739,'Original-state table inventory')
    sources={};source_stats=[]
    for item in ex['originals']:
        a,b,l=item['a'],item['b'],item['L'];key=(a,b,l);diag=item['diagnostics'];rr=diag['rows']
        need(key not in sources and (a,b) in PAIRS and l in range(3),'Source uniqueness')
        need(diag['meta']['run']==ex['source_run']['meta'] and (diag['meta']['si'],diag['meta']['sj'],diag['meta']['l'])==key,'Source producer/block metadata')
        need(item['eig_sha']==manifest['sha256'][f'blocks/s{a}_s{b}_L{l}/eig.ckpt/payload.jls'],'Frozen eig hash')
        E=np.array([r['energy'] for r in rr]);C=np.array([r['c2'] for r in rr]);need(np.all(np.diff(E)>=0),'Sorted original E')
        for i,r in enumerate(rr,1):
            hist=old[a,b,l,i];current=newtable[a,b,l,i]
            need(hist['eig_sha']==current['eig_sha']==item['eig_sha'] and hist['state_key']==current['state_key'],'Exact source gauge/index/state key')
            for field,col in [('energy','energy'),('c2','C2'),('rh','H_residual'),('rc','C2_residual'),('norm','norm')]:
                need(float(hist[col])==r[field]==float(current[col]),'Original diagnostic exact correspondence')
            need(0<=r['rh']<=1e-6 and 0<=r['rc']<=1e-6 and abs(r['norm']-1)<=1e-6,'Original residual/norm')
        near('original_C2_integer',C,np.rint(C),1e-5)
        sources[key]=dict(E=E,C=C,sha=item['eig_sha'],dim=diag['dim'],max_h=max(r['rh'] for r in rr))
        source_stats.append(dict(pair=[a,b],L=l,count=len(E),max_H_residual=max(r['rh'] for r in rr),max_C2_residual=max(r['rc'] for r in rr)))
    need(len(sources)==18 and sum(len(s['E']) for s in sources.values())==739,'All original states')
    for w in ex['witnesses']:
        key=w['a'],w['b'],w['L'];s=sources[key];r=w['data']
        need(r['code_sha']==code and r['source_sha']==s['sha'] and r['basis_sha']==BASIS and r['package_sha']==PACKAGE,'Source action witness provenance')
        need(r['all_original_states_checked']==len(s['E']),'All-source action witness')
        for field in ('max_H_residual','max_C2_residual','max_C2_label_difference','orthogonality'):need(0<=r[field]<=1e-6,'Source action witness diagnostic')
    gatefile=DATA/'benchmark/results/job-3269/acceptance.toml';gate=read(gatefile)
    need(ex['import_acceptance']['sha']==sha(gatefile) and tomllib.loads(ex['import_acceptance']['text'])==gate,'Import acceptance exact bytes')
    need(hashlib.sha256(ex['import_acceptance']['text'].encode()).hexdigest()==sha(gatefile),'Embedded gate text digest')
    need(gate['status']=='passed' and gate['checkpoint_reuse_authorized'] is True and gate['candidate_code_sha256']==code and gate['semantic_sha256']==ex['semantic_sha'],'Accepted producer contract')
    used=set();lineage=Counter()
    def producer(kind,path,record):
        ident=record['identity'] if kind=='kk_edge' else record
        if ident['code_sha']==code:
            need(ident['profile_sha']==ex['profile_sha'] and ident['package_sha']==PACKAGE,'Fresh producer execution signature')
            need(record['semantic_sha']==ex['semantic_sha'],'Fresh semantic signature');lineage['fresh_'+kind]+=1;return
        receipt=ex['import_receipts'][path];r=receipt['data'];used.add(path)
        need(r['schema']=='zhou-semantic-checkpoint-import-v1' and r['kind']==kind,'Import schema/kind')
        need(r['validation_status']==('passed_import_target_contract' if kind=='target' else 'passed_import_raw_edge_requires_reprojection'),'Import validation level')
        need(r['producer_package_sha256']==ident['package_sha']==PACKAGE,'Imported package')
        need(hashlib.sha256(receipt['text'].encode()).hexdigest()==receipt['sha'] and tomllib.loads(receipt['text'])==r,'Receipt text/digest')
        need(r['semantic_identity']==r['producer_semantic_identity']==ex['semantic_identity'],'Imported same physics')
        need(r['acceptance_manifest_sha256']==sha(gatefile) and r['consumer_code_sha256']==code and r['consumer_profile_sha256']==ex['profile_sha'],'Imported consumer/gate identity')
        need(r['producer_code_sha256']==ident['code_sha'] and ident['code_sha'] in gate['accepted_producer_code_sha256'],'Old producer code preserved')
        need(r['producer_profile_sha256']==ident['profile_sha'] and ident['profile_sha'] in gate['accepted_producer_profile_sha256'],'Old producer profile preserved')
        need(r['producer_runner_sha256']==ident['runner_sha'] and ident['runner_sha'] in gate['accepted_producer_runner_sha256'],'Old producer runner')
        need(r['payload_sha256']==h[path+'/payload.jls'] and r['source_job_id']=='3264' and r['original_payload_and_producer_metadata_unchanged'] is True,'Imported original payload')
        if kind=='target':need(r['index_sha256']==ex['metadata_index_sha256'][path],'Imported index binding')
        else:need(r['original_source_eig_sha256']==ident['source_sha'] and r['target_payload_sha256']==ident['target_sha'],'Imported gauges')
        lineage['imported_'+kind]+=1
    targets={};target_stats=[]
    for item in ex['targets']:
        t=item['data'];key=t['a'],t['b'],t['l'];a,b,l=key;E=np.array(t['E']);C=np.array(t['d']['C2']);n=len(E)
        path=outroot+f'/targets/s{a}_s{b}_L{l}.ckpt';producer('target',path,t)
        need(item['sha']==h[path+'/payload.jls'] and key not in targets,'Target SHA/uniqueness')
        need(t['source_run_sha']==RUN and t['basis_sha']==BASIS and t['status']=='guarded_lowest_window','Target physical/status')
        need(0<n<=t['dim'] and np.all(np.diff(E)>=0) and np.isfinite(E).all(),'Target dimensions/energies')
        required=max(max(sources[a,b,s]['E']) for s in range(3) if l in ([1] if s==0 else [s-1,s,s+1]))
        near('target_required_energy',t['required_energy'],required,0);near('target_guard_metadata',t['guard_energy'],required,0)
        full=n==t['dim'];gap=float(E[-1]-E[-2]);margin=float(E[-1]-required)
        need(full or gap>1e-5 and margin>1e-5,'Closed target frontier')
        near('target_C2_integer',C,np.rint(C),1e-5)
        for field in ('rh','rc'):
            v=np.array(t['d'][field]);need(len(v)==n and np.isfinite(v).all() and min(v)>=0 and max(v)<=1e-6,'Target residual')
        need(0<=t['d']['orthogonality']<=1e-6,'Target orthogonality')
        inherited=t['provenance']=='frozen_hash_pinned_unfiltered_lowest_prefix_with_fresh_H_C2_action_check'
        if inherited:
            s=sources[key];need(t['original_eig_sha']==s['sha'] and t['dim']==s['dim'],'Inherited exact gauge');near('inherited_E',E,s['E'],0);near('inherited_C2',C,s['C'],1e-6)
        else:
            need(t['provenance']=='unfiltered_SR_random_full_basis' and t['independent_provenance']=='unfiltered_SR_random_full_basis','Unfiltered solve identity')
            need(t['independent_seed']==99871+100*a+10*b+l and t['converged']>=t['requested'] and t['independent_converged']>=n,'Complete independent prefix')
            need(0<=t['independent_max_energy_error']<=1e-7 and t['independent_min_subspace_singular_value']>=1-1e-5,'Independent full-prefix subspace/energy')
            for f in ('independent_max_H_residual','independent_max_C2_residual','independent_orthogonality'):need(0<=t[f]<=1e-6,'Independent residual/orthogonality')
        targets[key]=dict(E=E,C=C,sha=item['sha'],dim=t['dim'],raw=t)
        target_stats.append(dict(pair=[a,b],L=l,count=n,dimension=t['dim'],inherited_original_gauge=inherited,frontier_margin=margin,terminal_gap=gap,max_H_residual=max(t['d']['rh']),max_C2_residual=max(t['d']['rc']),orthogonality=t['d']['orthogonality'],independent_seed=t.get('independent_seed'),independent_max_energy_error=t.get('independent_max_energy_error'),independent_min_subspace_singular_value=t.get('independent_min_subspace_singular_value')))
    need(len(targets)==24,'All targets')
    coef=np.array(ex['calibration']['coefficients']);near('fixed_generator_coefficients',coef,[-755.7433015281274,742.0870816175697],0)
    alpha=ex['calibration']['alpha'];near('fixed_alpha',alpha,.6274643111551614,0)
    edges={};maps={};negative_norms=[];lowering_margins=[]
    for e in ex['edges']:
        a,b,li,lf=e['a'],e['b'],e['li'],e['lf'];key=a,b,li,lf;s=sources[a,b,li];t=targets[a,b,lf]
        path=outroot+f'/kk/edges/s{a}_s{b}_L{li}_to_L{lf}.ckpt';producer('kk_edge',path,e)
        need(key not in edges and lf in ([1] if li==0 else [li-1,li,li+1]),'Angular edge inventory')
        need(e['identity']['source_sha']==s['sha'] and e['identity']['target_sha']==t['sha'],'Edge exact gauges')
        need(e['identity']['generator_sha']==expected_files['ZhouGenerator.jl'],'Generator convention')
        for field,expected in [('source_E',s['E']),('source_C2',s['C']),('target_E',t['E']),('target_C2',t['C'])]:near('edge_'+field,e[field],expected,0)
        A,B=map(np.asarray,e['overlaps']);G=np.asarray(e['image_gram']);M=coef[0]*A+coef[1]*B
        need(A.shape==B.shape==(len(t['E']),len(s['E'])) and G.shape==(len(s['E']),2,2),'Matrix shapes')
        for candidate in (A,B):need(np.linalg.norm(candidate*(abs(t['C'][:,None]-s['C'][None,:])>1e-5))<=1e-6*max(1,np.linalg.norm(candidate)),'C2 selection rule')
        near('Gram_symmetry',G,G.transpose(0,2,1),1e-10)
        need(np.min(np.linalg.eigvalsh(G))>=-1e-10,'Positive image Gram')
        for q,mat in enumerate((A,B)):need(np.all(np.sum(abs(mat)**2,axis=0)<=G[:,q,q]+1e-7*np.maximum(1,G[:,q,q])),'Candidate capture bound')
        raw=np.einsum('i,nij,j->n',coef,G,coef);term=np.sum(abs(coef[None,:,None]*G*coef[None,None,:]),axis=(1,2));bound=12*np.finfo(float).eps/(1-12*np.finfo(float).eps)*term
        need(np.all(raw>=-bound),'Combined image norm beyond cancellation bound')
        need(np.all(np.sum(M*M,axis=0)<=raw+1e-8*np.maximum(1,raw)),'Combined capture bound')
        for j in np.flatnonzero(raw<0):negative_norms.append(dict(edge=list(key),source_index=int(j+1),raw_norm2=float(raw[j]),arithmetic_bound=float(bound[j])))
        atol=max(1e-8,10*(s['max_h']+max(t['raw']['d']['rh'])));near('edge_lowering_tolerance',e['energy_atol'],atol,1e-15)
        frontier=math.inf if len(t['E'])==t['dim'] else t['E'][-1]
        need(float(e['target_frontier'])==frontier and bool(e['target_full'])==(len(t['E'])==t['dim']),'Edge frontier')
        need(np.all(s['E']<frontier-atol),'Every saved source globally guarded');lowering_margins.append(float(frontier-atol-max(s['E'])))
        if li==lf:
            W=np.asarray(e['basis_overlap']);near('B_isometry',W.T@W,np.eye(len(s['E'])),2e-6)
            near('B_H_intertwining',(t['E'][:,None]-s['E'][None,:])*W,np.zeros_like(W),2e-6)
            near('B_C2_intertwining',(t['C'][:,None]-s['C'][None,:])*W,np.zeros_like(W),2e-5)
            for mat in (A,B):near('same_L_original_gauge_Hermiticity',W.T@mat,(W.T@mat).T,2e-6,1e-7)
            maps[a,b,li]=W
        edges[key]=dict(raw=e,M=M)
    need(len(edges)==42 and used==set(ex['import_receipts']),'All edge/import identities consumed')
    for a,b in PAIRS:
        need(targets[a,b,0]['raw'].get('original_eig_sha')==sources[a,b,0]['sha'],'L0 original gauge')
        maps[a,b,0]=np.eye(len(sources[a,b,0]['E']))
        for c in range(2):
            f=maps[a,b,2].T@np.asarray(edges[a,b,1,2]['raw']['overlaps'][c]);r=maps[a,b,1].T@np.asarray(edges[a,b,2,1]['raw']['overlaps'][c]);near('L21_signed_conjugacy',r,-np.sqrt(5/3)*f.T,2e-6,1e-7)
            f=maps[a,b,1].T@np.asarray(edges[a,b,0,1]['raw']['overlaps'][c]);r=np.asarray(edges[a,b,1,0]['raw']['overlaps'][c]);near('L10_signed_conjugacy',r,-np.sqrt(3)*f.T,2e-6,1e-7)
    channels=[];threshold_counts=Counter();all_residuals=[];threshold_near=[];minimum_k2=0;mode_map={};source_weights={};raw_k2={}
    for p in ex['projections']:
        a,b,l=p['a'],p['b'],p['L'];s=sources[a,b,l]
        need(p['source_sha']==s['sha'] and p['source_indices']==list(range(1,len(s['E'])+1)),'Projection source inventory')
        need([t for t,_ in p['threshold_channels']]==list(THRESHOLDS),'Four thresholds')
        need(p['calibration']==ex['calibration'] and p['profile_sha']==ex['profile_sha'] and p['runner_sha']==expected_files['run_kk.jl'],'Projection/calibration producer')
        for threshold,chs in p['threshold_channels']:
            need({c['C2'] for c in chs}==set(np.rint(s['C']).astype(int)) and len(chs)==len({c['C2'] for c in chs}),'Unique complete C2 channels')
            need(sum(len(c['source_ids']) for c in chs)==len(s['E']),'All original sources at each threshold')
            for c in chs:
                ids=np.array(c['source_ids'],int)-1;C=c['C2'];E=s['E'][ids]
                need(not c['excluded_ids'] and not c['missing_L'] and c['status']=='finite_saved_window_complete_K_action' and c['CFT_primary_certified'] is False,'Coverage/CFT scope')
                need(np.array_equal(ids,np.flatnonzero(abs(s['C']-C)<1e-5)),'C2 source grouping')
                K2=np.zeros((len(ids),len(ids)))
                for lf in ([1] if l==0 else [l-1,l,l+1]):
                    t=targets[a,b,lf];e=edges[a,b,l,lf];ti=np.flatnonzero(abs(t['C']-C)<1e-5)
                    mat=e['M'][np.ix_(ti,ids)];lower=(t['E'][ti,None]<E[None,:]-e['raw']['energy_atol']);K=mat*lower
                    K2+=(2*lf+1)/(2*l+1)*(K.T@K)
                near('rebuilt_K2',K2,c['K2'],2e-7);values,U=np.linalg.eigh((K2+K2.T)/2);minimum_k2=min(minimum_k2,float(min(values)))
                near('rebuilt_K2_spectrum',values,c['k2_values'],2e-7)
                kept=U[:,values<=threshold];energies,V=np.linalg.eigh(kept.T@(E[:,None]*kept));rebuiltQ=kept@V
                Q=np.asarray(c['Q'],float).reshape(len(ids),len(c['energies']))
                near('Q_orthogonality',Q.T@Q,np.eye(Q.shape[1]),1e-7)
                near('rebuilt_Q_projector',Q@Q.T,rebuiltQ@rebuiltQ.T,2e-7)
                near('rebuilt_mixed_energies',energies,c['energies'],2e-7)
                near('projected_H_diagonalization',Q.T@(E[:,None]*Q),np.diag(c['energies']),2e-7)
                residual=np.linalg.norm(E[:,None]*Q-Q*np.array(c['energies'])[None,:],axis=0)
                near('rebuilt_Hmix_residual',residual,c['energy_mixing_residual'],2e-7)
                nearest=int(np.argmin(abs(values-threshold)));distance=float(abs(values[nearest]-threshold));threshold_near.append(dict(pair=[a,b],L=l,C2=C,threshold=threshold,min_eigenvalue_distance=distance,nearest_K2_eigenvalue=float(values[nearest]),eigenvalue_index=nearest+1,kept_at_this_threshold=bool(values[nearest]<=threshold)))
                threshold_counts[threshold]+=Q.shape[1]
                for row,i in enumerate(ids):
                    source_weights[a,b,l,int(i+1),threshold]=float(np.sum(Q[row,:]**2));raw_k2[a,b,l,int(i+1)]=float(K2[row,row])
                for j,r in enumerate(residual):
                    rec=dict(pair=[a,b],L=l,C2=C,threshold=threshold,mode=j+1,Hmix_energy=float(r),Hmix_delta=float(alpha*r),energy=float(energies[j]),K2_expectation=float(Q[:,j]@K2@Q[:,j]))
                    all_residuals.append(rec);mode_map[f's{a}_s{b}_L{l}_C2{C}_t{threshold:g}_m{j+1}']=rec
                channels.append(dict(pair=[a,b],L=l,C2=C,threshold=threshold,source_count=len(ids),kept=Q.shape[1]))
    need(len(ex['projections'])==18,'18 projection blocks')
    # Bind measured original-gauge basis maps exported to identity processing.
    maprows=rows(DATA/'audit/full_results-3270/target_basis_maps.csv');map_count=0
    for r in maprows:
        a,b=map(int,r['pair'].replace('s','').split('_'));l=int(r['L']);i=int(r['target_index'])-1;j=int(r['original_index'])-1
        need(r['original_eig_sha']==sources[a,b,l]['sha'] and r['target_eig_sha']==targets[a,b,l]['sha'],'Exported B source labels')
        near('exported_B_entries',float(r['real']),maps[a,b,l][i,j],0);need(float(r['imag'])==0,'Real B map');map_count+=1
    cal=ex['calibration'];near('calibration_alpha_from_current',2/(ex['calibration_current']['diagnostics']['rows'][cal['current']-1]['energy']-cal['E0']),alpha,1e-10)
    # Independently solve the real two-coefficient quadratic constrained fit.
    ce=edges[0,0,0,1]['raw'];v,sidx=cal['vacuum']-1,cal['singlet']-1;desc=cal['descendant']-1
    amplitudes=np.array([m[desc][sidx] for m in ce['overlaps']]);amplitudes*=np.sign(amplitudes[np.argmax(abs(amplitudes))])
    G=np.asarray(ce['image_gram'])[v];target=math.sqrt(2*alpha*(sources[0,0,0]['E'][sidx]-cal['E0']))
    feasible=target*amplitudes/np.dot(amplitudes,amplitudes);z=np.array([-amplitudes[1],amplitudes[0]])
    fit=feasible-z*(z@G@feasible)/(z@G@z)
    near('independent_constrained_generator_fit',fit,coef,1e-5)
    near('generator_calibration_constraint',amplitudes@coef,target,1e-8)
    near('generator_vacuum_leakage',float(coef@G@coef),cal['leakage'],1e-7)
    # Recheck downstream identity labels and every saved original-gauge link.
    identity_folder=DATA/'results/full_N11-3270/identity';identity=read(identity_folder/'report.json')
    need(identity['source_audit_sha']==sha(DATA/'audit/full_results-3270/audit.json') and identity['script_sha']==sha(DATA/'ope/new_target_identity.py'),'Identity report source/script')
    for name,digest in identity['output_sha256'].items():need(sha(identity_folder/name)==digest,'Identity output hash')
    master=rows(identity_folder/'finite_N_identity_master.csv');need(len(master)==739,'739 identity rows')
    for r in master:
        key=int(r['sA']),int(r['sB']),int(r['L']),int(r['index']);original=newtable[key]
        need(r['state_key']==original['state_key'] and r['eig_sha']==original['eig_sha'],'Identity exact original labels')
        for field in ('energy','C2','H_residual','C2_residual','norm'):near('identity_original_'+field,float(r[field]),float(original[field]),0)
        near('identity_raw_K2',float(r['raw_K2_complete_saved_target']),raw_k2[key],2e-7)
        for t in THRESHOLDS:near('identity_lowK_weight',float(r[f'low_K_subspace_weight_t{t}']),source_weights[(*key,t)],2e-7)
        need(r['CFT_primary_certified']=='False' and r['all_original_sources_globally_guarded']=='True','Identity finite-window interpretation')
    projected=rows(identity_folder/'projection_identity_master.csv');need(len(projected)==len(mode_map),'Projected identity inventory')
    for r in projected:
        m=mode_map[r['projection_id']]
        for field,expected in [('energy',m['energy']),('Hmixres',m['Hmix_energy']),('H_mixing_delta',m['Hmix_delta']),('K2_expectation',m['K2_expectation'])]:near('identity_projected_'+field,float(r[field]),expected,2e-7)
        need(r['CFT_primary_certified']=='False','Projected CFT claim')
    mapped={}
    for (a,b,li,lf),e in edges.items():
        if lf==3:continue
        s=sources[a,b,li];t=targets[a,b,lf]
        K=e['M']*(abs(t['C'][:,None]-s['C'][None,:])<1e-5)*(t['E'][:,None]<s['E'][None,:]-e['raw']['energy_atol'])
        mapped[a,b,li,lf]=maps[a,b,lf].T@K
    link_count=0;seen_links=set()
    for r in rows(identity_folder/'mapped_original_gauge_lowering_links.csv'):
        a,b=map(int,r['pair'].replace('s','').split('_'));li,lf=int(r['source_L']),int(r['target_L']);i,j=int(r['source_index']),int(r['target_index'])
        index=a,b,li,lf,i,j;need(index not in seen_links,'Duplicate identity link');seen_links.add(index)
        need(r['source_state_key']==newtable[a,b,li,i]['state_key'] and r['target_state_key']==newtable[a,b,lf,j]['state_key'],'Mapped link exact original labels')
        near('identity_signed_lowering_link',complex(float(r['real']),float(r['imag'])),mapped[a,b,li,lf][j-1,i-1],2e-6);link_count+=1
    need(link_count==sum(m.size for m in mapped.values()),'Complete mapped link inventory')
    worst_target=max((dict(pair=[t['data']['a'],t['data']['b']],L=t['data']['l'],state_index=j+1,C2=t['data']['d']['C2'][j],energy=t['data']['E'][j],C2_residual=rc) for t in ex['targets'] for j,rc in enumerate(t['data']['d']['rc'])),key=lambda r:r['C2_residual'])
    worst_original=max((dict(pair=[b['a'],b['b']],L=b['L'],state_index=i+1,energy=r['energy'],C2=r['c2'],C2_residual=r['rc']) for b in ex['originals'] for i,r in enumerate(b['diagnostics']['rows'])),key=lambda r:r['C2_residual'])
    calibration_transition=dict(pair=[0,0],source_L=0,source_index=sidx+1,source_energy=ce['source_E'][sidx],source_C2=ce['source_C2'][sidx],target_L=1,target_index=desc+1,target_energy=ce['target_E'][desc],target_C2=ce['target_C2'][desc],scaled_gap=alpha*(ce['target_E'][desc]-ce['source_E'][sidx]),gap_minus_one=cal['descendant_gap_error'])
    artifact_hashes={p.relative_to(DATA).as_posix():sha(p) for p in DATA.rglob('*') if p.is_file()}
    result=dict(status='independent_N11_small_matrix_numerical_review_pass',N=11,job_id=3270,candidate_code_sha256=code,
        source_run_sha256=RUN,basis_sha256=BASIS,semantic_sha256=ex['semantic_sha'],source_blocks=source_stats,
        source_state_count=739,target_count=24,target_states=sum(t['count'] for t in target_stats),targets=target_stats,
        inherited_target_count=sum(t['inherited_original_gauge'] for t in target_stats),independent_target_count=sum(not t['inherited_original_gauge'] for t in target_stats),
        angular_edges=42,projection_channel_threshold_blocks=len(channels),projected_modes_by_threshold={str(k):v for k,v in threshold_counts.items()},
        imported_producer_lineage=dict(lineage),import_receipts_verified=len(used),embedded_checkpoint_digests_cross_bound=len(h),downloaded_audit_B_entries_verified=map_count,
        original_identity_rows_verified=len(master),projected_identity_rows_verified=len(projected),signed_mapped_original_links_rebuilt=link_count,worst_target_C2_residual=worst_target,
        worst_original_C2_residual=worst_original,calibration_transition=calibration_transition,
        maximum_reconstruction_errors=metrics,minimum_K2_eigenvalue=minimum_k2,minimum_source_to_target_guard_margin=min(lowering_margins),
        nearest_K2_thresholds=sorted(threshold_near,key=lambda x:x['min_eigenvalue_distance'])[:12],largest_Hmix_modes=sorted(all_residuals,key=lambda x:x['Hmix_delta'],reverse=True)[:15],
        Hmix_delta_above_0_05_by_threshold={str(t):sum(r['threshold']==t and r['Hmix_delta']>.05 for r in all_residuals) for t in THRESHOLDS},
        negative_combined_Gram_norms_within_arithmetic_bound=negative_norms,calibration_descendant_gap_error=cal['descendant_gap_error'],
        limitations=['Large original/target eigenvectors and checkpoint payloads were not downloaded: 123 payload hashes are cross-bound against independently pinned original metadata/import receipts, not recomputed from those absent bytes.',
        'Target H/C2 residuals, orthogonality, and second-seed subspace checks are verified cluster evidence; no local Julia or large-H/C2 action rerun is claimed.',
        'Six L0 targets inherit the original lowest-prefix producer evidence; the other18 targets carry recorded independent-seed evidence, including four targets whose original producer was Job3264.',
        'Original source-window terminal multiplets remain uncertified; complete lowering action here means all739 saved source states within guarded finite target windows.',
        'Low-K subspaces can have nonzero H mixing; large reported Hmix modes are not automatically energy eigenstates or CFT primaries.',
        'Per-source image Gram lacks cross-source complement terms, so mixed-Q uncaptured norm is not reconstructed.',
        'OPE amplitudes and their physical interpretation are reviewed separately by the parent task.'],
        local_input_sha256=artifact_hashes,reviewer_sha256=sha(__file__))
    OUT.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:result[k] for k in ('status','source_state_count','target_count','target_states','angular_edges','projection_channel_threshold_blocks','projected_modes_by_threshold','imported_producer_lineage','maximum_reconstruction_errors','minimum_K2_eigenvalue','minimum_source_to_target_guard_margin','Hmix_delta_above_0_05_by_threshold','calibration_descendant_gap_error')},indent=2))


if __name__=='__main__':main()
