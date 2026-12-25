"""Rebuild the tables from the three aggregate reviews, original ED tables and local C++ tests."""
import ast,csv,hashlib,json,math
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
SRC=HERE/'source'
ED=Path('E:/CodeXFiles/fuzzy sphere计算事务')
project=HERE.parents[1]
def read(p):
    return json.loads(p.read_bytes())
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def lines(k):
    return [json.loads(x) for x in (SRC/(k+'_audit.jsonl')).read_text(encoding='utf-8-sig').splitlines()]
def save(p,rows):
    with (HERE/p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in rows for k in x)))
        w.writeheader()
        w.writerows(rows)

ed_log=[]
def row(p,n):
    p=ED/p
    with p.open(encoding='utf-8-sig') as f:
        (i,r),=[(i,r) for i,r in enumerate(csv.DictReader(f),2) if int(r['N'])==n and float(r['g'])==1.]
    assert r['status']=='ok' and float.fromhex(r['g_hex'])==1.
    ed_log.append(dict(N=n,path=str(p),row=i,sha256=sha(p),g_hex=r['g_hex'],status=r['status'],
                       energies={k:v for k,v in r.items() if (k in ('E0','m2_component','Gamma0_norm2') or k.startswith('E_')) and v!='NaN'}))
    return r

table=ast.parse((project/'dqcp_v2/cluster_stage1_campaign.py').read_text(encoding='utf8'))
refs=next(ast.literal_eval(node.value) for node in table.body if isinstance(node,ast.AnnAssign) and node.target.id=='STAGE1_EXACT_ED')
def exact(n):
    fig=row(f'fig3_m2_submit_20261023/results_wide/N{n}/results.csv',n)
    e0=float(fig['E0'])
    out=dict(energy=e0,m2=float(fig['m2_component']),phi_perp=float(fig['E_phi'])-e0)
    assert abs(out['m2']-4*math.pi*float(fig['Gamma0_norm2']))<1e-12
    fs=['raw/N8/results_5582.csv','TableV/results_raw/N8/results_5663.csv'] if n==8 else [
        'raw/N12_B/results_5583.csv','raw/N12_L/results_5581.csv','TableV/results_raw/N12_B2/results_5660.csv','TableV/results_raw/N12_L1/results_5678.csv']
    for f in fs:
        r=row('stfig5_results_20261026/'+f,n)
        base=float(r['E_E0'])
        assert abs(base-e0)<1e-10
        for k,name in [('J','current_J'),('S','E_S'),('T','tensor_T'),('dphi','dphi'),('ddphi','ddphi'),('dJ','dJ'),('dT','dT')]:
            if f.startswith('TableV') != (k in ['dJ','dT']):continue
            if math.isfinite(float(r['E_'+k])):
                out[name]=float(r['E_'+k])-base
    out['DeltaS_J']=2*out['E_S']/out['current_J']
    ref=refs[n,1.]
    u=ED/f'DQCP_audit_Nle12_20261101/data/N{n:02d}/unified/gscan_stfig5.csv'
    assert sha(u)==ref['stfig5_sha256']
    mapping=dict(energy='E0',m2='m2',phi_perp='E_phi',E_S='E_S',tensor_T='E_T',current_J='E_J',
                 dphi='E_dphi',ddphi='E_ddphi',DeltaS_J='DeltaS_J')
    assert len(out)==11
    err=max(abs(out[k]-ref[v]) for k,v in mapping.items())
    assert err<1e-11
    print('ED',n,'max deviation from fixed reference',err)
    return out

current=lines('current')
stage=lines('stage')
assert len(current)==6 and len(stage)==4 and sum(r['verified'] for r in current)==7680
refs_ed={n:exact(n) for n in (8,12)}
(HERE/'ed.json').write_text(json.dumps(dict(values=refs_ed,source=ed_log),ensure_ascii=False,indent=2),encoding='utf8')
previous=read(HERE.parent/'so5_v2_review_20261211/audit_values.json')['cluster_stage1']['points']
data=[]
seen=set()
for r in stage:
    n=r['N']
    name=f"N{n}_g1.0_{r['arm']}"
    p=SRC/f'stage1_{name}.json'
    pre=previous[name]
    assert pre['sha256']==sha(p)==r['manifest_sha256']
    doc=read(p)
    seen.add((doc['seed'],doc['task_id']))
    s=pre['s']
    estimates={k:[v['value'],v['se']] for k,v in {**s['eq'],**s['mult']}.items()}
    estimates.update(E_S=[s['sing']['E_S'],s['sing']['se']],DeltaS_J=[s['sing']['DeltaS_J'],s['sing']['DeltaS_J_se']])
    delta=max(abs(i-j) for k,v in estimates.items() for i,j in zip(v,r['estimates'][k]))
    print(name,'largest abs diff including SE',delta)
    assert delta<1e-10
    for k,(v,se) in r['estimates'].items():
        ref=refs_ed[n].get(k)
        rec=dict(N=n,g=1,arm=r['arm'],complete_chains=r['chains'],planned=r['planned'],quantity=k,ED=ref,
            PQMC=v,chain_SE=se,signed_z=(v-ref)/se if ref is not None else None,
            diff_percent=100*(v/ref-1) if ref is not None else None,
            max_chain_JK_variance_share=r['top_chain'].get(k),max_obs_squared_influence_share=r['top_measurement'].get(k))
        if k in r['late']:
            v2,e2=r['late'][k]['estimate']
            x,y=r['late'][k]['shift']
            rec.update(window=str(doc['plan']['multiplet_fit_window']),late_diagnostic=v2,late_SE=e2,late_z=(v2-ref)/e2,late_minus_old=x,paired_SE=y)
        if k in r['swapped']:
            rec.update(window=str(doc['plan']['singlet_fit_window']) if k=='E_S' else 'original paired windows',swapped=r['swapped'][k][0],swapped_SE=r['swapped'][k][1])
        data.append(rec)
save('stage1_vs_ed.csv',data)
audit=[]
for r in current:
    n=r['N']
    ed=refs_ed[n]['current_J']
    arm=r['arm']
    name=f'N{n}_g1.0'
    rpt=read(SRC/f'{name}_current.json')
    report=rpt['records'][arm]
    f=report['fits']['current']
    mp=SRC/f'{name}_{arm}.json'
    doc=read(mp)
    assert sha(mp)==report['manifest_sha256']
    assert (doc['seed'],doc['task_id']) not in seen
    seen.add((doc['seed'],doc['task_id']))
    ids=doc['planned_chain_ids']
    assert ids==sorted(doc['completed_chain_ids'])==list(range(r['verified']))
    assert len(set(report['checkpoint_hashes']))==len(ids)
    assert [c['sha256'] for c in doc['checkpoint_files']]==report['checkpoint_hashes']
    plan=doc['plan']
    def centered(plan):
        return np.array(sorted([tuple(x) for x in np.array(plan['pairs'])*plan['dt']-plan['theta']/2]))
    pairs={tuple(x) for x in plan['pairs']}
    assert len(pairs)==len(plan['taus'])*4 and all((plan['slices']-b,plan['slices']-a) in pairs for a,b in pairs)
    assert np.allclose(centered(plan),centered(read(SRC/f'{name}_main.json')['plan']),rtol=0,atol=1e-11)
    if n==12:assert sha(mp)==read(SRC/'merge.json')['arms'][arm]['merged_sha256']
    v,se=r['registered']['val'],r['registered']['se']
    rec=dict(N=n,g=1,arm=arm,chains=r['verified'],theta=doc['theta'],dt=doc['dt'],ED_J=ed,J=v,chain_SE=se,
        signed_z=(v-ed)/se,diff_percent=100*(v/ed-1),window=str(f['window']),budget=f['budget'],
        fit_status=f['status'],checks_failed=','.join(f['failed_checks']),B3_B1_pass=f['B3_minus_B1']['consistent'],
        arm_plateau_flag=rpt['current']['flags'][arm+'_plateau'],overall=rpt['current']['status'])
    for k,m in [('registered',f),('late_early',f['comparisons']['late_minus_early']),('tail_full',f['comparisons']['following_minus_full']),('drift',f['B3_minus_B1'])]:
        assert abs(m.get('value',m.get('difference'))-r[k]['val'])<1e-10 and abs(m['se']-r[k]['se'])<1e-10
    for k in ['old','new_old','early','late','tail','late_early','tail_full','B1','B2','B3','drift','drift32']:
        rec[k],rec[k+'_se']=r[k]['val'],r[k]['se']
    for k in ['late_early','tail_full']:
        rec[k+'_bound']=abs(rec[k])+2*rec[k+'_se']
    rec.update({'vs_main_'+k:x for k,x in rpt['current']['controls'].get(arm,{}).items()})
    assert math.isclose(rec['budget'],0.05*v,abs_tol=1e-12)
    if arm!='main':
        assert math.isclose(rec['vs_main_budget'],0.05*rpt['records']['main']['fits']['current']['value'],abs_tol=1e-12)
    rec.update(max_chain_share_main=r['max_chain_jk_share']['registered'],max_chain_share_tail_difference=r['max_chain_jk_share']['tail_full'])
    audit.append(rec)
save('current_vs_ed.csv',audit)

bench=HERE.parent/'so5_v2_cpp_production_20261212'
manifest=read(bench/'manifest.json')
checks=[]
for n in (8,12):
    mp=read(SRC/f'stage1_N{n}_g1.0_main.json')
    plan=mp['plan']
    ids=[]
    zs=[]
    for rep in (0,1):
        p=bench/f'releasecheck/N{n}_r{rep}/guarded'
        for f in ('checkpoint.npz','timing.json','trace.npz'):
            assert sha(p/f)==manifest[(p/f).relative_to(bench).as_posix()]['sha256']
        meta=read(p/'timing.json')
        assert all(meta[k]==mp[k] for k in ['seed','task_id','warmup','block_length','measure_every','slices'])
        ids.extend(meta['chain_ids'])
        with np.load(p/'checkpoint.npz',allow_pickle=False) as z:
            assert list(z['chain_ids'])==meta['chain_ids']
            if n==8 and rep==0:
                with np.load(project/'dqcp_data/analysis8/summary.npz',allow_pickle=False) as single:
                    assert all(np.array_equal(single[k],z['series_'+k][0]) for k in ['weight','m2','energy','accept'])
            zs.append({k:z[k].real for k in z if k.startswith(('series_','B1_','B2_','B3_'))})
    assert ids==list(range(4 if n==8 else 2))
    arr={k:np.concatenate([z[k] for z in zs]) for k in zs[0]}
    overlap=next(x['benchmark_overlap'] for x in stage if x['N']==n and x['arm']=='main')
    w=arr['series_weight']
    out=dict(N=n,seed=mp['seed'],task_id=mp['task_id'],ids=ids,chains=len(ids),n_measurements=w.size)
    for k in ['energy','m2']:
        x=arr['series_'+k]
        mean=np.sum(w*x)/w.sum()
        assert abs(mean-overlap[k])<1e-9
        h=(w*(x-mean))**2
        i,j=np.unravel_index(h.argmax(),h.shape)
        out.update({k:mean,k+'_max_obs_h2_share':h.max()/h.sum(),k+'_peak_chain':i,k+'_measurement_1based':j+1,
                    k+'_without_top_obs':mean-w[i,j]*(x[i,j]-mean)/(w.sum()-w[i,j])})
    t=np.array(plan['taus'])
    steps=np.diff(plan['pairs'],axis=1).ravel()
    for k in ('phi_perp','current_J','tensor_T','dphi','ddphi','dJ','dT'):
        x=sum(arr[f'B{i}_channel_{k}'] for i in [1,2,3]).sum(axis=0)
        c=np.array([x[steps==j].mean() for j in plan['lags']])/w.sum()
        lo,hi=plan['multiplet_fit_window']
        ix=(t>=lo-1e-10)&(t<=hi+1e-10)
        out[k]=-np.polyfit(t[ix],np.log(c[ix]),1)[0] if min(c[ix])>0 else None
    checks.append(out)
save('cpp_replays.csv',checks)
for item in data:
    if item['arm']=='main':
        print(item['N'],item['quantity'],*[round(item[k],5) if item[k]!=None else '-' for k in ('PQMC','chain_SE','ED','signed_z')])
print('all checks passed')

