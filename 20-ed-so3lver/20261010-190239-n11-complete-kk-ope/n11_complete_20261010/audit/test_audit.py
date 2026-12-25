"""Actual N4/N6 matrix replay and fail-closed mutations of actual N11 export."""
import copy,csv,hashlib,json,tomllib
from pathlib import Path
import numpy as np
from audit_v1 import Audit,check_gram,solve_projection,near,need,save_json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def matrix(p,shape=None):
    rs=rows(p)
    if shape is None:shape=(max(int(r['row']) for r in rs),max(int(r['column']) for r in rs))
    m=np.zeros(shape);seen=set()
    for r in rs:
        ij=int(r['row'])-1,int(r['column'])-1
        need(ij not in seen and 0<=ij[0]<shape[0] and 0<=ij[1]<shape[1],'Matrix indices');seen.add(ij)
        need(abs(float(r['imag']))<1e-12,'Unexpected complex fixture');m[ij]=float(r['real'])
    need(len(seen)==m.size,'Incomplete fixture matrix');return m
def lowN(N):
    base=ROOT/'zhou_v0.0.5/n12_gstar_20261008/code/post_tests'/f'N{N}_final_v2_post'
    cal=tomllib.loads((base/'calibration.toml').read_text());coeff=np.array(cal['coefficients']);edges={};tracked={}
    def track(p):tracked[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
    track(base/'calibration.toml')
    for li,lf in [(0,1),(1,0),(1,1),(1,2),(2,1),(2,2),(2,3)]:
        d=base/'exports'/f'kk_L{li}_L{lf}';meta=tomllib.loads((d/'identity.toml').read_text());track(d/'identity.toml')
        sr,tr=rows(d/'source_states.csv'),rows(d/'target_states.csv');G=np.zeros((len(sr),2,2))
        for r in rows(d/'image_gram.csv'):G[int(r['source_index'])-1,int(r.get('candidate_p',r.get('p')))-1,int(r.get('candidate_q',r.get('q')))-1]=float(r['value'])
        fixture=dict(source_energy=[float(r['energy']) for r in sr],target_energy=[float(r['energy']) for r in tr],overlap_density=matrix(d/'candidate1.csv',(len(tr),len(sr))),overlap_pair=matrix(d/'candidate2.csv',(len(tr),len(sr))),image_gram=G)
        M,_,_=check_gram(fixture,coeff)
        edges[li,lf]=dict(M=M,E=np.array(fixture['source_energy']),T=np.array(fixture['target_energy']),C=np.array([round(float(r['C2'])) for r in tr]),meta=meta)
        for f in ['source_states.csv','target_states.csv','image_gram.csv','candidate1.csv','candidate2.csv']:track(d/f)
    count=0
    for d in (base/'exports').glob('projection_L[012]_C2_*'):
        status=tomllib.loads((d/'status.toml').read_text())
        if not (d/'Q.csv').is_file():continue
        li=status['source_L'];c2=status['C2'];ids=np.array(status['source_indices'])-1
        first=edges[li,1 if li==0 else li-1];E=first['E'][ids];K2=np.zeros((len(ids),len(ids)))
        for lf,w in ([(1,3.)] if li==0 else [(lf,(2*lf+1)/(2*li+1)) for lf in [li-1,li,li+1]]):
            e=edges[li,lf];target=np.flatnonzero(e['C']==c2);M=e['M'][np.ix_(target,ids)];K=M*(e['T'][target,None]<E[None,:]-e['meta']['strict_lowering_energy_atol']);K2+=w*K.T@K
        near(matrix(d/'K2.csv'),K2,f'N{N} L{li} C2{c2} rebuilt K2',atol=1e-7)
        sol=solve_projection(K2,E,.25);Q=matrix(d/'Q.csv',(len(ids),len(sol['energies'])))
        near(Q@Q.T,sol['Q']@sol['Q'].T,f'N{N} low-space projector',atol=1e-7)
        near(Q.T@(E[:,None]*Q),np.diag(sol['energies']),f'N{N} mixed energy',atol=1e-7)
        for f in ['status.toml','K2.csv','Q.csv']:track(d/f)
        count+=1
    need(count>=5,'Insufficient lowN real channels');return dict(N=N,channels=count,status='pass',input_sha256=tracked)

def mutations():
    original=json.loads((HERE/'job3043_export.json').read_text(encoding='utf-8-sig'));results=[]
    def run(name,mutate):
        d=copy.deepcopy(original);mutate(d)
        try:Audit(d).run_audit()
        except (ValueError,KeyError,IndexError) as exc:results.append(dict(name=name,status='rejected',reason=str(exc)));return
        raise AssertionError('Mutation accepted: '+name)
    run('missing_component',lambda d:d['edges'].pop())
    run('wrong_eigenvector_SHA',lambda d:d['edges'][0]['data'].__setitem__('source_eig_sha','0'*64))
    run('wrong_g',lambda d:d['blocks'][0]['diagnostics']['meta']['run'].__setitem__('g',.95))
    run('negative_Gram',lambda d:d['edges'][0]['data']['image_gram'][0][0].__setitem__(0,-1.))
    run('wrong_signed_conjugacy',lambda d:d['edges'][1]['data']['overlap_density'][0].__setitem__(0,1.))
    run('wrong_CG_weight',lambda d:d['spin1_summary']['weights'].__setitem__(0,1.))
    run('wrong_calibration_index',lambda d:d['scalar_summary']['calibration'].__setitem__('singlet_index',6))
    def channel(d):return next(c for c in d['scalar_summary']['channels']['(0, 0)'] if c.get('result') and 'projected_coefficients' in c['result'])
    run('corrupt_Q',lambda d:channel(d)['result']['projected_coefficients'][0].__setitem__(0,2.))
    run('corrupt_K2',lambda d:channel(d)['result']['k2_matrix'][0].__setitem__(0,2.))
    run('wrong_source_index',lambda d:channel(d)['source_indices'].__setitem__(0,2))
    run('wrong_source_pin',lambda d:d['source_sha256'].__setitem__('ZhouGenerator.jl','0'*64))
    run('wrong_run_SHA',lambda d:d.__setitem__('run_payload_sha256','0'*64))
    run('wrong_basis_SHA',lambda d:d.__setitem__('basis_payload_sha256','0'*64))
    run('wrong_checkpoint_map',lambda d:d['checkpoint_sha256'].__setitem__(d['spectrum_root']+'/blocks/s0_s0_L0/eig.ckpt/payload.jls','0'*64))
    return results

if __name__=='__main__':
    result=dict(lowN=[lowN(4),lowN(6)],negative=mutations(),test_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    save_json(HERE/'test_results.json',result);print(json.dumps(dict(lowN=[{k:r[k] for k in ['N','channels','status']} for r in result['lowN']],negative_rejected=len(result['negative']))))
