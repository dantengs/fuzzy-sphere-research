"""Merge Turn 6 campaigns and report weighted whole-chain ED diagnostics."""
import json,hashlib,argparse
from pathlib import Path
import numpy as np
from . import correlators,analysis,high_precision,propagator,model as model_module
from .campaign_turn5 import _json
from .campaign_turn6 import compare_ed
from .report_turn5 import exact_gaps,fmt


def _data(point):
    x=np.load(point['raw_path']);pairs=tuple(map(tuple,point['pairs']));ids=tuple(map(int,x['chain_ids']))
    keys=('weight_numerator','one_numerator','late_one_numerator','two_numerator')
    raw={k:sum(x[f'{b}_{k}'] for b in ('B1','B2','B3')) for k in keys}
    ts=sorted({v for pair in pairs for v in pair});index={v:i for i,v in enumerate(ts)};indices=tuple((index[a],index[b]) for a,b in pairs)
    lag=sorted({b-a for a,b in pairs});times=np.array(lag)*point['dt'];masks=[np.array([b-a==d for a,b in pairs]) for d in lag]
    def group(v):return np.stack([v[...,m,:,:].mean(axis=-3) for m in masks],axis=-3)
    def connected(data):return correlators.connected_whole_chain(data['two_numerator'],data['one_numerator'],data['weight_numerator'],indices,
                       late_one_numerator=data['late_one_numerator'],deterministic_weights=False)
    return x,pairs,ids,raw,times,masks,group,connected


def analyze_ratios(point):
    x,pairs,ids,raw,times,masks,group,connected=_data(point);n=len(ids);corr=connected(raw);op=2 if point['N']==5 else 1
    q=point['summary']['singlet'];loo_real=corr['loo'].real
    se=np.sqrt((n-1)/n*np.sum((loo_real-loo_real.mean(axis=0))**2,axis=0));difference=np.asarray(q['value'])-np.asarray(q['ed'])
    z=np.divide(difference,se,out=np.full_like(se,np.nan),where=se>0)
    q['se_complex_magnitude']=q['se'];q['se']=se;q['z_conditional']=z;q['se_convention']='weighted whole-chain delete-one, real component'
    point['ed_gate']=compare_ed(point['summary'])
    rawj=sum(x[f'{b}_channel_current_J'] for b in ('B1','B2','B3')).real
    jchain=np.stack([rawj[:,m].mean(axis=1) for m in masks],axis=1);weight=raw['weight_numerator'];den=weight.sum();total=jchain.sum(axis=0)
    j0=total/den;jloo=(total[None,:]-jchain)/(den-weight)[:,None]
    sing=group(corr['connected']);sl=group(corr['loo']);window=point['fit_window_tau'];out={}
    for model in ('raw','exp+c'):
        try:
            sf=analysis.fit_connected(times,sing[:,op,op],window,model=model);jf=analysis.fit_connected(times,j0,window)
            se_s=[analysis.fit_connected(times,v[:,op,op],window,model=model).value for v in sl]
            se_j=[analysis.fit_connected(times,v,window).value for v in jloo]
            if sf.value is None or jf.value is None or any(v is None for v in se_s+se_j):raise ValueError('fit or whole-chain replicate unresolved')
            ratios=2*np.array(se_s)/np.array(se_j);err=float(np.sqrt((n-1)/n*np.sum((ratios-ratios.mean())**2)))
            out[model]={'status':'CONDITIONAL_UNCONTROLLED','E_S':sf.value,'E_J':jf.value,'DeltaS_J':2*sf.value/jf.value,
                        'DeltaS_J_se':err,'method':'weighted same-chain delete-one ratio'}
        except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:out[model]={'status':'UNRESOLVED_FIT_OR_JACKKNIFE','reason':str(e)}
    # Stratified train/validation deletions preserve covariance with E_J.
    split=n//2;tr=np.arange(split);va=np.arange(split,n)
    try:
        def subset(ix):return {k:v[ix] for k,v in raw.items()}
        tc=connected(subset(tr));vc=connected(subset(va));t0=point['gevp_t0_tau'];td=point['gevp_td_tau']
        train=group(tc['connected']);valid=group(vc['connected']);ti=ids[:split];vi=ids[split:]
        def fit(a,b,ai,bi):return analysis.heldout_gevp(times,a,b,train_ids=ai,validation_ids=bi,t0=t0,td=td,fit_window=window)
        sg=fit(train,valid,ti,vi);jg=analysis.fit_connected(times,j0,window)
        if sg.value is None or jg.value is None:raise ValueError('central GEVP or J fit unresolved')
        replicates=[]
        for i in range(n):
            s=(fit(group(tc['loo'][i]),valid,ti[:i]+ti[i+1:],vi) if i<split else
               fit(train,group(vc['loo'][i-split]),ti,vi[:i-split]+vi[i-split+1:]))
            jj=analysis.fit_connected(times,jloo[i],window)
            if s.value is None or jj.value is None or s.diagnostics.get('rank')!=sg.diagnostics.get('rank'):raise ValueError('GEVP replicate or rank unresolved')
            replicates.append(2*s.value/jj.value)
        a=np.asarray(replicates[:split]);b=np.asarray(replicates[split:])
        err=float(np.sqrt((len(a)-1)/len(a)*np.sum((a-a.mean())**2)+(len(b)-1)/len(b)*np.sum((b-b.mean())**2)))
        out['gevp']={'status':'CONDITIONAL_UNCONTROLLED','E_S':sg.value,'E_J':jg.value,'DeltaS_J':2*sg.value/jg.value,
                     'DeltaS_J_se':err,'method':'stratified weighted train/validation delete-one','diagnostics':sg.diagnostics}
    except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:out['gevp']={'status':'UNRESOLVED_GEVP_OR_JACKKNIFE','reason':str(e)}
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--n4',type=Path,default=Path('dqcp_v2/validation_turn6_n4.json'))
    parser.add_argument('--n5',type=Path,default=Path('dqcp_v2/validation_turn6_n5.json'))
    parser.add_argument('--json-output',type=Path,default=Path('dqcp_v2/validation_ed_n4_n5.json'))
    parser.add_argument('--md-output',type=Path,default=Path('dqcp_v2/VALIDATION_ED_N4_N5.md'))
    args=parser.parse_args();paths=[args.n4,args.n5]
    sources=[json.loads(p.read_text(encoding='utf8')) for p in paths if p.exists()]
    doc={'schema':'dqcp-v2-turn6-report-v1','status':'UNRESOLVED_REQUIRED_GATES','sources':[str(p) for p in paths if p.exists()],
         'predeclared':sources[0]['predeclared'] if sources else {},'points':sum((s['points'] for s in sources),[]),
         'controls':sum((s['controls'] for s in sources),[]),'postprocessing':{'ratios':{},'exact_gaps':{}}}
    for point in doc['points']:
        if 'summary' not in point:continue
        key=f"N{point['N']}_g{point['g']:g}_{point['kind']}"
        doc['postprocessing']['ratios'][key]=analyze_ratios(point)
        stored=np.load(point['raw_path']);engine=propagator.Strang2Sym(point['N'],point['g'],point['dt']);checks=[]
        for criterion in ('max_condition','max_cut_logdet_spread'):
            index=int(np.argmax(stored['worst_'+criterion+'_scores']));fields=stored['worst_'+criterion+'_fields'][index]
            layers=np.stack([engine.layer(fields[i][None,:])[0] for i in range(point['slices'])])
            r=high_precision.bridge_decimal_check(layers,model_module.trial_frames(point['N'])[0],bridge_weight=point['bridge_weight'],
                                                   theta0=point['bridge_theta0'],geometry=point['bridge_geometry'])
            checks.append({'criterion':criterion,'chain_id':int(stored['chain_ids'][index]),'result':r})
        point['bridge_high_precision']={'status':'EMPIRICALLY_VERIFIED_HIGH_PREC' if all(c['result']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for c in checks) else 'UNRESOLVED_HIGH_PREC',
                                        'checked':checks,'scope':'only selected supplied binary64 paths and bridges'}
        for name in ('raw_path','exact_path'):
            p=Path(point[name]);point[name.replace('_path','_sha256')]=hashlib.sha256(p.read_bytes()).hexdigest()
    for p in doc['points']:
        if p.get('kind')!='base' or 'summary' not in p:continue
        key=f"N{p['N']}_g{p['g']:g}"
        try:doc['postprocessing']['exact_gaps'][key]=exact_gaps(p['N'],p['g'])
        except Exception as e:doc['postprocessing']['exact_gaps'][key]={'status':'UNRESOLVED_GAP_SEARCH','reason':str(e)}
    for p in doc['points']:
        if 'summary' not in p:continue
        ref=doc['postprocessing']['exact_gaps'].get(f"N{p['N']}_g{p['g']:g}",{});s=p['summary'];comp={}
        for label,key in (('phi','phi_perp'),('J','current_J'),('T','tensor_T')):
            fit=s['fits'].get(key,{});exact=ref.get(label,{}).get('gap');value=fit.get('value');se=fit.get('se')
            comp[label]={'status':'CONDITIONAL_NO_PREDECLARED_SPECTRAL_BUDGET' if value is not None and exact is not None and se else 'UNRESOLVED',
                         'value':value,'se':se,'ed_gap':exact,'z':(value-exact)/se if value is not None and exact is not None and se else None}
        exact=ref.get('S',{}).get('gap');comp['S']={}
        for method in ('raw','exp+c','gevp'):
            fit=s['singlet_diagnostics'].get(method,{});value=fit.get('value');se=fit.get('se')
            comp['S'][method]={'status':'CONDITIONAL_NO_PREDECLARED_SPECTRAL_BUDGET' if value is not None and exact is not None and se else 'UNRESOLVED',
                  'value':value,'se':se,'ed_gap':exact,'z':(value-exact)/se if value is not None and exact is not None and se else None}
        p['spectral_comparisons']=comp
    for c in doc['controls']:
        related=[p for p in doc['points'] if p.get('N')==c['N'] and p.get('g')==c['g'] and 'summary' in p]
        c['flags']['bridge_numerics']=len(related)==3 and all(p['bridge_high_precision']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for p in related)
        base=next((p for p in related if p['kind']=='base'),None)
        if base is not None:c['flags']['ed_curves']=base['ed_gate']['status']=='CONDITIONAL_PASS'
        c['flags']['spectral_ed_gate']='UNRESOLVED_NO_PREDECLARED_SPECTRAL_BUDGET'
    small=Path('dqcp_v2/validation_turn6_n2.json')
    if small.exists():doc['small_n2']=json.loads(small.read_text(encoding='utf8'))
    doc['python_source_sha256']={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(Path('dqcp_v2').glob('*.py'))}
    args.json_output.write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    lines=['# Turn 6：逐切片 pCN 与双桥 PQMC 的 N=4,5 ED 验证','',
      '**总体状态：UNRESOLVED。** 有限 Δτ 与投影深度的对照、全通道平台与谱门控须同时通过，才能接受最低单态。'
      '本轮采用轨道依赖双桥，旋角为 θ0/√N；与均匀 x/y 旋转不同。全部块数据、逐链时间序列及 SHA-256 见 JSON。','',
      '重加权结果是比值估计，具有有限样本比值偏差；整链留一标准误不包含未热化、模型或时间步误差。'
      'ESS 为权重 Kish 比例，不等于考虑时间相关后的有效样本比例。','',
      '单线程 BLAS、多进程实测先导：16 链、16 进程、80 时间片、44 个反射锚点对，'
      '逐切片 pCN + 双桥 + 全通道测量，N=4、5 分别为 0.368、0.396 秒/整批 sweep；'
      '分别将进程启动和 1 次 warmup 成本均摊到 9 次测量 sweep。','',
      '## 小体系桥接对照','']
    if 'small_n2' in doc:
        for q in doc['small_n2']['points']:
            s=q['summary'];e=s['equal']['energy'];m=s['equal']['m2']
            lines.append(f"- N=2, c={q['bridge_weight']}: E={fmt(e['value'])} ± {fmt(e['se'])} (ED {fmt(e['ed'])}), m²={fmt(m['value'])} ± {fmt(m['se'])} (ED {fmt(m['ed'])}); ESS={fmt(s['reweight_ess_fraction'])}。该比较仅一个有限 dt。")
    lines+=['','## 等时量、ESS 与块漂移','',
            '| N | g | 组 | dt | Θ | E ± SE | ED E | z | m² ± SE | ED m² | z | ESS | B1→B2→B3 m² | τ_int(m²), sweep |',
            '|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|']
    for p in doc['points']:
        if 'summary' not in p:continue
        s=p['summary'];e=s['equal']['energy'];m=s['equal']['m2'];blocks=s['block_summaries']['m2']
        vals=' → '.join(fmt(blocks[k]['value']) for k in ('B1','B2','B3'))
        lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {fmt(p['dt'])} | {fmt(p['theta'])} | {fmt(e['value'])} ± {fmt(e['se'])} | {fmt(e['ed'])} | {fmt(e['z_conditional'])} | {fmt(m['value'])} ± {fmt(m['se'])} | {fmt(m['ed'])} | {fmt(m['z_conditional'])} | {fmt(s['reweight_ess_fraction'])} | {vals} | {fmt(s['autocorrelation']['m2'].get('tau_int_sweeps'))} |")
    lines+=['','### 等时 S_L 对照','',
            '| N | g | 组 | L | QMC ± SE | ED | z |',
            '|---:|---:|---|---:|---:|---:|---:|']
    for p in doc['points']:
        if 'summary' not in p:continue
        q=p['summary']['equal']['S_L']
        for ell,(value,se,ref,z) in enumerate(zip(q['value'],q['se'],q['ed'],q['z_conditional'])):
            lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {ell} | {fmt(value)} ± {fmt(se)} | {fmt(ref)} | {fmt(z)} |")
    lines+=['','B1/B2/B3 的区块值与 per-chain 极值、中位数均在 JSON 中；B3−B2 与 B3−B1 采用固定等链权重的配对诊断，不自动证明已热化。','',
            '## 平台、GEVP 与控制','']
    for p in doc['points']:
        if 'summary' not in p:continue
        key=f"N{p['N']}_g{p['g']:g}_{p['kind']}";s=p['summary'];d=s['drift'];g=s['descendant_gls'];gd=g.get('diagnostics',{})
        lines.append(f"- **{key}**：plateau `{p['plateau_gate']['status']}`；全通道 ED 点检 `{p['ed_gate']['status']}`（max |z|={fmt(p['ed_gate'].get('max_abs_z'))}，阈值 {fmt(p['ed_gate'].get('bonferroni_threshold'))}）；GLS `{g['status']}`，χ²/dof={fmt(gd.get('chi2'))}/{gd.get('dof')}；B3−B2 z(E,m²)={fmt(d['energy']['z'])},{fmt(d['m2']['z'])}。")
        for name,v in p['plateau_gate'].get('channels',{}).items():
            lines.append(f"  {name} 平台 `{v['status']}`：两窗差 {fmt(v.get('difference'))} ± {fmt(v.get('se_difference'))}，限额 {fmt(v.get('budget'))}。")
        sg=s['singlet_diagnostics']['gevp'];gm=sg.get('model',{})
        if sg.get('value') is not None:lines.append(f"  留出链 GEVP：E={fmt(sg['value'])} ± {fmt(sg.get('se'))}，rank={gm.get('rank')}，训练 t0={fmt(gm.get('train_t0'))}, td={fmt(gm.get('train_td'))}。")
        if g['status']!='CONDITIONAL_PASS':lines.append('  ΔS_desc=`UNRESOLVED_DESCENDANT_GLS`。')
        else:lines.append(f"  α_eff={fmt(g.get('value'))} ± {fmt(g.get('se'))} 为条件结果；ΔS_desc 仍须通过全部谱门控。")
        for model,r in doc['postprocessing']['ratios'][key].items():
            if r.get('DeltaS_J') is not None:lines.append(f"  {model}：E_S={fmt(r['E_S'])}, E_J={fmt(r['E_J'])}, ΔS(J)={fmt(r['DeltaS_J'])} ± {fmt(r['DeltaS_J_se'])}；条件性结果。")
            else:lines.append(f"  {model}：`{r['status']}`。")
        lines.append('  通道拟合：'+', '.join(f"{k}={fmt(v.get('value'))} ({v['status']})" for k,v in s['fits'].items())+'。')
        comp=p['spectral_comparisons']
        lines.append('  谱与 ED（条件性）：'+', '.join(f"{k}: {fmt(comp[k]['value'])} ± {fmt(comp[k]['se'])} / ED {fmt(comp[k]['ed_gap'])}, z={fmt(comp[k]['z'])}" for k in ('phi','J','T'))+'。')
        lines.append('  单态谱与 ED：'+', '.join(f"{k}: {fmt(v['value'])} ± {fmt(v['se'])} / ED {fmt(v['ed_gap'])}, z={fmt(v['z'])}" for k,v in comp['S'].items())+'。')
    for c in doc['controls']:
        lines.append(f"- 控制 N={c['N']}, g={c['g']:g}: `{c['status']}`，{c['flags']}。")
        for k,r in c['equal_observable_controls'].items():
            lines.append(f"  {k}：dt 差 {fmt(r['dt']['difference'])} ± {fmt(r['dt']['se_difference'])}；Θ 差 {fmt(r['theta']['difference'])} ± {fmt(r['theta']['se_difference'])}；不做步长外推。")
    lines+=['','谱 ED 总门控尚未集成到自动 PASS 决策；即便单项条件通过，也不能将总体标为 PASS。','',
            '## ED 低能谱重叠搜索','']
    for key,r in doc['postprocessing']['exact_gaps'].items():
        lines.append('- '+key+'：'+', '.join(f"{k}={fmt(r.get(k,{}).get('gap'))} ({r.get(k,{}).get('status','UNRESOLVED')})" for k in ('S','J','phi','T'))+'。')
    lines+=['','各值来自有限个低能 ED 本征态的算符重叠搜索，不等同完整量子数分类。','',
            '## Decimal 最坏路径抽检','',
            '| N | g | 组 | 筛选 | 最大 QR 与 70 位差 | 50 与 70 位差 | 条件数 | 状态 |',
            '|---:|---:|---|---|---:|---:|---:|---|']
    for p in doc['points']:
        if 'summary' not in p:continue
        for c in p['high_precision'].get('checked',[]):
            r=c['result'];e=r.get('max_abs_discrepancy',{});d=r.get('precision_difference',{})
            lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {c['criterion']} | {fmt(max(e.values()) if e else None)} | {fmt(max(d.values()) if d else None)} | {fmt(r.get('max_condition'))} | {r['status']} |")
    lines+=['','| N | g | 组 | 桥路径选择 | 三个 log 权重最大偏差 | 50/70 位差 | 状态 |',
            '|---:|---:|---|---|---:|---:|---|']
    for p in doc['points']:
        if 'summary' not in p:continue
        for c in p['bridge_high_precision']['checked']:
            r=c['result'];d=r.get('log_component_discrepancy',[]);e=r.get('precision_difference',[])
            lines.append(f"| {p['N']} | {p['g']:g} | {p['kind']} | {c['criterion']} | {fmt(max(d) if d else None)} | {fmt(max(e) if e else None)} | {r['status']} |")
    lines+=['','物理传播子的所选最坏路径与最长滞后端点、以及对应无桥/两桥行列式均经独立 50/70 位重算。'
            '它是所选路径的经验一致性检查，并非全路径或传播子、桥构造误差的严格上界。桥行列式结果见 JSON `bridge_high_precision`。','',
            '## 逐锚点有限 Θ 全通道对比','',
            '下表是重加权 QMC 均值 ± 整链留一误差、精确有限 Θ ED 和条件 z；不同锚点高度相关。','']
    for p in doc['points']:
        if 'summary' not in p:continue
        s=p['summary'];lines += [f"### N={p['N']}, g={p['g']:g}, {p['kind']}",'',
            '| τ | t1 | t2 | 算符 | QMC ± SE | ED | z |','|---:|---:|---:|---|---:|---:|---:|']
        for i,(a,b) in enumerate(p['pairs']):
            for name,q in s['channels'].items():
                lines.append(f"| {fmt((b-a)*p['dt'])} | {fmt(a*p['dt'])} | {fmt(b*p['dt'])} | {name} | {fmt(q['value'][i])} ± {fmt(q['se'][i])} | {fmt(q['ed'][i])} | {fmt(q['z_conditional'][i])} |")
            q=s['singlet'];rels=[r for r in (0,2,4) if r<p['N']]
            for k,r in enumerate(rels):
                for h,rh in enumerate(rels):
                    lines.append(f"| {fmt((b-a)*p['dt'])} | {fmt(a*p['dt'])} | {fmt(b*p['dt'])} | V{r},V{rh} | {fmt(q['value'][i][k][h])} ± {fmt(q['se'][i][k][h])} | {fmt(q['ed'][i][k][h])} | {fmt(q['z_conditional'][i][k][h])} |")
        lines.append('')
    lines+=['## 边界','',
            '- 单次局域 pCN 更新对目标满足详细平衡；固定顺序扫描的整轮核一般不满足可逆性，但保持目标分布。',
            '- 两座桥不自动证明所有内切面奇异方向被覆盖，也不证明方差有限或已热化。',
            '- 常数基底 `exp+c`、raw 和留出链 GEVP 均为条件性模型；失败或误差过大时不报告可信最低单态。',
            '- 未跑 N=8；Turn 5 原报告和 JSON 已备份为带 `_TURN5`/`_turn5` 后缀的文件。']
    args.md_output.write_text('\n'.join(lines)+'\n',encoding='utf8')
    print('report complete',len(doc['points']),'points',flush=True)

if __name__=='__main__':main()
