"""Reanalyze saved chain sums and generate a fail-closed validation report."""
import json,hashlib,argparse
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh
from . import analysis,correlators,ed,operators


def exact_gaps(n,g):
    """Find low-state spectral overlaps; finite eigenspace, not identity labels."""
    source,h=ed.hamiltonian(n,g,0);k=min(96,len(source)-1)
    es,vs=eigsh(h,k=k,which='SA',v0=np.ones(len(source)),tol=1e-10)
    order=np.argsort(es);es=es[order];vs=vs[:,order];ground=vs[:,0];e0=es[0]
    result={'ground_energy':float(e0),'ground_degenerate':bool(es[1]-es[0]<1e-8),'searched_source_eigenstates':k}
    def lowest(values,vectors,vec):
        weights=np.abs(vectors.conj().T@vec)**2;tol=max(float(weights.max())*1e-9,1e-12)
        ix=np.flatnonzero((values-e0>1e-7)&(weights>tol))
        if not len(ix):return {'status':'UNRESOLVED_NO_OVERLAP_IN_SEARCH'}
        i=int(ix[0]);return {'status':'CONDITIONAL_LOWEST_FOUND','gap':float(values[i]-e0),'weight':float(weights[i]),'threshold':tol}
    transformed=[ed.pair_operator(source,operators.pair_modes(n,r))@ground for r in (0,2,4) if r<n]
    w=sum(np.abs(vs.conj().T@x)**2 for x in transformed);mask=(es-e0>1e-7)&(w>max(float(w.max())*1e-9,1e-12))
    index=np.flatnonzero(mask)
    result['S']={'status':'CONDITIONAL_LOWEST_FOUND','gap':float(es[index[0]]-e0),'weight':float(w[index[0]])} if len(index) else {'status':'UNRESOLVED_NO_OVERLAP_IN_SEARCH'}
    target,ht=ed.hamiltonian(n,g,1,lz=0);count=min(96,len(target)-1)
    e,v=eigsh(ht,k=count,which='SA',v0=np.ones(len(target)),tol=1e-10);order=np.argsort(e);e=e[order];v=v[:,order]
    for label,name in (('phi','phi_perp'),('J','current_J')):
        _,a=operators.one_body_channel(n,name,m=0);o=ed.one_body_matrix(source,target,a)
        result[label]=lowest(e,v,o@ground)
    target2,h2=ed.hamiltonian(n,g,2,lz=0);count2=min(96,len(target2)-1)
    e2,v2=eigsh(h2,k=count2,which='SA',v0=np.ones(len(target2)),tol=1e-10);order=np.argsort(e2);e2=e2[order];v2=v2[:,order]
    _,a=operators.one_body_channel(n,'phi_perp',m=0)
    o=ed.one_body_matrix(target,target2,a)@ed.one_body_matrix(source,target,a)
    result['T']=lowest(e2,v2,o@ground)
    result['scope']='finite low-eigenstate search; operator overlap threshold; not a full quantum-number classification'
    return result


def ratio_from_raw(point,model):
    """Recompute both fits on each identical whole-chain deletion."""
    p=Path(point['raw_path']);x=np.load(p);pairs=tuple(map(tuple,point['pairs']));count=len(x['chain_ids'])
    keys=('weight_numerator','one_numerator','late_one_numerator','two_numerator')
    data={k:sum(x[f'{b}_{k}'] for b in ('B1','B2','B3')) for k in keys}
    all_times=sorted({t for pair in pairs for t in pair});index={t:i for i,t in enumerate(all_times)}
    pair_indices=tuple((index[a],index[b]) for a,b in pairs)
    singlet=correlators.connected_whole_chain(data['two_numerator'],data['one_numerator'],data['weight_numerator'],pair_indices,
                late_one_numerator=data['late_one_numerator'],deterministic_weights=True)
    lag=sorted({b-a for a,b in pairs});times=np.array(lag)*point['dt'];mask=[np.array([j-i==t for i,j in pairs]) for t in lag]
    def group(v):return np.stack([v[...,m,:,:].mean(axis=-3) for m in mask],axis=-3)
    central=group(singlet['connected']);loo=group(singlet['loo']);op=2 if point['N']>=5 else 1
    chan=sum(x[f'{b}_channel_current_J'] for b in ('B1','B2','B3'))/data['weight_numerator'][:,None]
    jc=np.stack([chan[:,m].real.mean(axis=1) for m in mask],axis=1)
    try:
        e=analysis.fit_connected(times,central[:,op,op],point['fit_window_tau'],model=model)
        j=analysis.fit_connected(times,jc.mean(axis=0),point['fit_window_tau'])
        el=[analysis.fit_connected(times,a[:,op,op],point['fit_window_tau'],model=model).value for a in loo]
        jl=[analysis.fit_connected(times,(jc.sum(axis=0)-jc[i])/(count-1),point['fit_window_tau']).value for i in range(count)]
        if e.value is None or j.value is None or any(z is None for z in el+jl):raise ValueError('one or more fits unresolved')
        ratios=2*np.asarray(el)/np.asarray(jl);se=float(np.sqrt((count-1)/count*np.sum((ratios-ratios.mean())**2)))
        return {'status':'CONDITIONAL_UNCONTROLLED_PLATEAU','E_S':e.value,'E_J':j.value,'DeltaS_J':2*e.value/j.value,
                'DeltaS_J_se':se,'model':model,'uncertainty':'paired whole-chain delete-one',
                'acceptance_status':'UNRESOLVED_REQUIRED_GATES'}
    except (ValueError,ArithmeticError,np.linalg.LinAlgError) as exc:
        return {'status':'UNRESOLVED_FIT_OR_JACKKNIFE','reason':str(exc)}


def recalculate_singlet_real_uncertainty(point):
    """Real-part jackknife SE; preserve the earlier complex-magnitude SE."""
    x=np.load(point['raw_path']);pairs=tuple(map(tuple,point['pairs']))
    keys=('weight_numerator','one_numerator','late_one_numerator','two_numerator')
    data={k:sum(x[f'{b}_{k}'] for b in ('B1','B2','B3')) for k in keys}
    times=sorted({t for p in pairs for t in p});index={t:i for i,t in enumerate(times)}
    ref=correlators.connected_whole_chain(data['two_numerator'],data['one_numerator'],data['weight_numerator'],
        tuple((index[a],index[b]) for a,b in pairs),late_one_numerator=data['late_one_numerator'],deterministic_weights=True)
    loo=ref['loo'].real;n=len(loo);se=np.sqrt((n-1)/n*np.sum((loo-loo.mean(axis=0))**2,axis=0))
    q=point['summary']['singlet'];q['se_complex_magnitude']=q['se'];q['z_using_complex_magnitude']=q['z_conditional']
    diff=np.asarray(q['value'])-np.asarray(q['ed']);z=np.divide(diff,se,out=np.full_like(se,np.nan),where=se>0)
    q['se']=se.tolist();q['z_conditional']=[[[(float(v) if np.isfinite(v) else None) for v in row] for row in mat] for mat in z]
    q['se_convention']='whole-chain delete-one standard error of the real component'


def fmt(x,digits=4):
    if x is None:return '—'
    try:
        if not np.isfinite(x):return '—'
        return f'{x:.{digits}g}'
    except (TypeError,ValueError):return '—'


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--input',type=Path,default=Path('dqcp_v2/validation_ed_n4_n5.json'))
    parser.add_argument('--report',type=Path,default=Path('dqcp_v2/VALIDATION_ED_N4_N5.md'))
    args=parser.parse_args();path=args.input;doc=json.loads(path.read_text(encoding='utf8'))
    for extra in ('dqcp_v2/validation_turn5_n5_early.json','dqcp_v2/validation_turn5_n5_highg.json'):
        early=Path(extra)
        if early.exists():
            e=json.loads(early.read_text(encoding='utf8'))
            seen={(p['N'],p['g'],p['kind']) for p in doc['points']}
            for p in e['points']:
                if (p['N'],p['g'],p['kind']) not in seen:doc['points'].append(p)
    doc['status']='UNRESOLVED_REQUIRED_GATES'
    doc['postprocessing']={'paired_ratio_fits':{},'derived_spectra':{},'exact_gap_search':{},
                           'python_source_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest()
                                                   for p in sorted(Path('dqcp_v2').glob('*.py'))}}
    for point in doc['points']:
        if 'summary' not in point:continue
        key=f"N{point['N']}_g{point['g']:g}_{point['kind']}"
        for name in ('raw_path','exact_path'):
            source=Path(point[name]);point[name.replace('_path','_sha256')]=hashlib.sha256(source.read_bytes()).hexdigest()
        recalculate_singlet_real_uncertainty(point)
        doc['postprocessing']['paired_ratio_fits'][key]={model:ratio_from_raw(point,model) for model in ('raw','exp+c')}
        doc['postprocessing']['derived_spectra'][key]={
            'DeltaS_desc':{'status':'UNRESOLVED_REQUIRED_GATES','value':None,
                           'reason':'GLS fit alone does not establish plateau, dt and Theta convergence'},
            'DeltaS_J_gevp':{'status':'UNRESOLVED_PAIRED_RATIO_NOT_VALIDATED','value':None}}
    for n in (4,5):
        if any(p['N']==n and p['g']==1 for p in doc['points']):
            try:doc['postprocessing']['exact_gap_search'][str(n)]=exact_gaps(n,1.)
            except Exception as exc:doc['postprocessing']['exact_gap_search'][str(n)]={'status':'UNRESOLVED_GAP_SEARCH','reason':str(exc)}
    path.write_text(json.dumps(doc,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    lines=['# N=4,5 PQMC 与有限 Θ ED 验证：Turn 5','',
      '**总体：UNRESOLVED。** 本次为探索性验证，尚不能接受单态谱。'
      '误差采用独立整链波动；热化、dt 与 Θ 控制仍可能存在系统误差。'
      '复数逐链原始和与精确参考矩阵保存在 JSON 所指路径中。','',
      '## 内核验证与计时','',
      'Shared QR was independently compared with the previous pair-by-pair QR on 14 anchors, 4 chains and 80 slices: '
      'N=4 took 0.0442 s versus 0.6935 s (15.7x); N=5 took 0.0531 s versus 0.7791 s (14.7x). '
      'These timings concern Green functions alone, not a claim of 150x end-to-end acceleration. '
      'The multi-anchor pilot with 32 chains, 16 processes, 40 slices and 10 reflected pairs took 0.182 and 0.214 s per aggregate measured sweep for N=4 and N=5 respectively, including startup amortized over 30 sweeps. '
      'N=5 V0/V2/V4 all-one-point and all-3x3 two-point functions also passed independent 7,456-state Lz-sector Fock insertion at a nontrivial orbital-diagonal fixed field. '
      'The complete N=5, g=1 baseline was repeated with 8 and 16 processes: all 83 saved arrays were bitwise identical. '
      'The dense mode-intermediate implementation has no established O(N^3) total bound.','',
      '## 采样与等时量对比','',
      '| N | g | run | dt | Theta | accept | E ± SE | ED E | z | m² ± SE | ED m² | z | tau(E) | tau(m²) |',
      '|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for p in doc['points']:
        if 'summary' not in p:continue
        s=p['summary'];e=s['equal']['energy'];m=s['equal']['m2'];ac=s['autocorrelation']
        lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {fmt(p['dt'])} | {fmt(p['theta'])} | {fmt(s['acceptance'])} | {fmt(e['value'])} ± {fmt(e['se'])} | {fmt(e['ed'])} | {fmt(e['z_conditional'])} | {fmt(m['value'])} ± {fmt(m['se'])} | {fmt(m['ed'])} | {fmt(m['z_conditional'])} | {fmt(ac['energy']['tau_int'])} | {fmt(ac['m2']['tau_int'])} |")
    lines+=['','### 等时结构因子','',
            '| N | g | run | L | QMC ± SE | finite-Theta ED | z |',
            '|---:|---:|---|---:|---:|---:|---:|']
    for p in doc['points']:
        if 'summary' not in p:continue
        q=p['summary']['equal']['S_L']
        for ell,(value,se,ref,z) in enumerate(zip(q['value'],q['se'],q['ed'],q['z_conditional'])):
            lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {ell} | {fmt(value)} ± {fmt(se)} | {fmt(ref)} | {fmt(z)} |")
    lines+=['','所有 z 值以已有链样本为条件，不同锚点的偏差彼此相关。'
            '自相关窗缺失或序列过短时为未解决；z 小并不能证明已经热化。','','## 门控与条件性谱估计','']
    for p in doc['points']:
        if 'summary' not in p:continue
        s=p['summary'];key=f"N{p['N']}_g{p['g']:g}_{p['kind']}";fits=s['fits'];sg=s['singlet_diagnostics']
        lines.append(f"- **{key}:** numerical spot check `{p['high_precision']['status']}`; energy/m² B3−B2 z = {fmt(s['drift']['energy']['z'])}/{fmt(s['drift']['m2']['z'])}; raw/exp+c/GEVP = `{sg['raw']['status']}` / `{sg['exp+c']['status']}` / `{sg['gevp']['status']}`; descendant GLS `{s['descendant_gls']['status']}`.")
        gevp=sg['gevp'];gm=gevp.get('model',{})
        if gevp.get('value') is not None:lines.append(f"  留出链 GEVP: E={fmt(gevp['value'])} ± {fmt(gevp.get('se'))}, metric rank={gm.get('rank')}, t0={fmt(gm.get('train_t0'))}, td={fmt(gm.get('train_td'))}.")
        gls=s['descendant_gls'];gd=gls.get('diagnostics',{})
        if gd:lines.append(f"  后代 GLS: χ²/dof={fmt(gd.get('chi2'))}/{gd.get('dof')}, p={fmt(gd.get('p'))}, α={fmt(gls.get('value'))} ± {fmt(gls.get('se'))}.")
        for model,r in doc['postprocessing']['paired_ratio_fits'][key].items():
            if 'DeltaS_J' in r:lines.append(f"  {model}: conditional E_S={fmt(r['E_S'])}, E_J={fmt(r['E_J'])}, ΔS(J)={fmt(r['DeltaS_J'])} ± {fmt(r['DeltaS_J_se'])}; gate unresolved.")
        lines.append('  Channel fit statuses: '+', '.join(f"{k}={fmt(v.get('value'))} ({v['status']})" for k,v in fits.items())+'.')
    lines+=['','### 预声明的 dt 与 Θ 控制','']
    lines+=['这些控制目前只集成等时 E 和 m²；`all_channel_plateaux` 与 '
            '`finite_theta_extrapolation` 尚未实现为完整自动检验，`whole_path_error_bound` '
            '是本原型额外保守要求。它们固定为 false，表示未完成，不能解释为实测失败。','']
    for c in doc['controls']:
        lines.append(f"- N={c['N']}, g={c['g']:g}: `{c['status']}`, flags `{c['flags']}`.")
        for k,v in c['equal_observable_controls'].items():
            lines.append(f"  {k}: dt difference {fmt(v['dt_control']['difference'])} ± {fmt(v['dt_control']['se_difference'])}, Theta difference {fmt(v['theta_control']['difference'])} ± {fmt(v['theta_control']['se_difference'])}; no extrapolation.")
    lines+=['','### Decimal 最坏路径抽检','',
            '| N | g | run | selected by | max |QR−70 digit| | max |50−70 digit| | condition | cut logdet spread | status |',
            '|---:|---:|---|---|---:|---:|---:|---:|---|']
    for p in doc['points']:
        if 'summary' not in p:continue
        for check in p['high_precision'].get('checked',[]):
            r=check['result'];errs=r.get('max_abs_discrepancy',{});deltas=r.get('precision_difference',{})
            lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {check['criterion']} | {fmt(max(errs.values()) if errs else None)} | {fmt(max(deltas.values()) if deltas else None)} | {fmt(r.get('max_condition'))} | {fmt(r.get('max_cut_logdet_spread'))} | {r['status']} |")
    lines+=['','### g=1 的 ED 低能重叠搜索','',
            '仅在有限个低能 ED 本征态中按算符重叠搜索，并非完整多重态分类。','']
    for n,r in doc['postprocessing']['exact_gap_search'].items():
        lines.append(f"- N={n}: "+', '.join(f"{key}: {fmt(r.get(key,{}).get('gap'))} ({r.get(key,{}).get('status','UNRESOLVED')})" for key in ('S','J','phi','T'))+'.')
    lines+=['','## 逐锚点有限 Θ ED 对比','',
            '每行给出 QMC 均值 ± 整链标准误、ED 与条件性 z。'
            '单态为跨链减除的一点连通矩阵；角动量分量采用固定等权平均。','']
    for p in doc['points']:
        if 'summary' not in p:continue
        s=p['summary'];lines += [f"### N={p['N']}, g={p['g']:g}, {p['kind']}",'',
            '| tau | t1 | t2 | observable | QMC ± SE | finite-Theta ED | z |',
            '|---:|---:|---:|---|---:|---:|---:|']
        for k,(a,b) in enumerate(p['pairs']):
            tau=(b-a)*p['dt']
            for name,q in s['channels'].items():
                lines.append(f"| {fmt(tau)} | {fmt(a*p['dt'])} | {fmt(b*p['dt'])} | {name} | {fmt(q['value'][k])} ± {fmt(q['se'][k])} | {fmt(q['ed'][k])} | {fmt(q['z_conditional'][k])} |")
            q=s['singlet'];rels=[x for x in (0,2,4) if x<p['N']]
            for i,ri in enumerate(rels):
                for j,rj in enumerate(rels):
                    lines.append(f"| {fmt(tau)} | {fmt(a*p['dt'])} | {fmt(b*p['dt'])} | V{ri},V{rj} | {fmt(q['value'][k][i][j])} ± {fmt(q['se'][k][i][j])} | {fmt(q['ed'][k][i][j])} | {fmt(q['z_conditional'][k][i][j])} |")
        lines.append('')
    lines+=['## 数值与物理限制','',
            '- 50/70 位 Decimal 仅经验性抽检选定最坏测量路径及端点，并未给出整个马尔可夫链或传播子构造误差的上界。',
            '- 并非每个耦合都已建立长时间平台、统计热化及独立 dt/Θ 控制，故无 `PASS`。',
            '- 自旋通道已平均角动量 M，但仅记录一个升自旋分量；本轮未运行 N=8。',
            '- `exp+c` 与留出链 GEVP 均为条件模型，不能单独证明已分离最低单态。',
            '- 已保留原始数据和 ED 矩阵，见 `validation_ed_n4_n5.json` 及其对应原始数据目录。']
    args.report.write_text('\n'.join(lines)+'\n',encoding='utf8')
    print('report complete',len(doc['points']),'points',flush=True)

if __name__=='__main__':main()
