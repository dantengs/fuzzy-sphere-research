"""Fail-closed Turn 7 focused validation from weighted chain checkpoints."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from . import analysis,high_precision,model,propagator
from .campaign_turn6 import compare_ed
from .campaign_turn5 import _json
from .report_turn5 import exact_gaps,fmt
from .report_turn6 import _data,analyze_ratios


def primary_snr_and_ratio(point):
    """Fixed-split GEVP and its jointly resampled ratio with E_J."""
    x,pairs,ids,raw,times,masks,group,connected=_data(point);n=len(ids);split=n//2
    indices=(1,2) if point['N']==5 else (1,);op=indices[-1];window=point['fit_window']
    corr=connected(raw);central=group(corr['connected']);loo=group(corr['loo'])
    try:raw_snr=analysis.signal_to_noise_gate(times,central[:,op,op],loo[:,:,op,op],window,min_snr=2.)
    except ValueError:raw_snr={'status':'UNRESOLVED_SIGNAL_WINDOW'}
    def sub(ix):return {k:v[ix] for k,v in raw.items()}
    def sel(mat):return np.take(np.take(mat,indices,axis=-2),indices,axis=-1)
    tc=connected(sub(np.arange(split)));vc=connected(sub(np.arange(split,n)))
    train=sel(group(tc['connected']));valid=sel(group(vc['connected']));ti=ids[:split];vi=ids[split:]
    t0=point['training_t0'];td=point['training_td']
    def fit(a,b,ai,bi,win):return analysis.heldout_gevp(times,a,b,train_ids=ai,validation_ids=bi,t0=t0,td=td,fit_window=win)
    out={'raw_snr':raw_snr,'gevp':{'status':'UNRESOLVED_GEVP'},'gevp_snr':{'status':'UNRESOLVED_GEVP'},
         'gevp_plateau':{'status':'UNRESOLVED_GEVP'},'DeltaS_J':{'status':'UNRESOLVED_GEVP'}}
    try:
        val=fit(train,valid,ti,vi,window);rank=val.diagnostics.get('rank')
        if val.value is None or rank!=len(indices):return out
        v=np.array(val.diagnostics['vector_real'])+1j*np.array(val.diagnostics['vector_imag'])
        curve=np.einsum('i,tij,j->t',v.conj(),valid,v)
        vloo=sel(group(vc['loo']));curves=np.einsum('i,ctij,j->ct',v.conj(),vloo,v)
        out['gevp_snr']=analysis.signal_to_noise_gate(times,curve,curves,window,min_snr=2.)
        rawj=sum(x[f'{b}_channel_current_J'] for b in ('B1','B2','B3')).real
        jchain=np.stack([rawj[:,m].mean(axis=1) for m in masks],axis=1);w=raw['weight_numerator'];total=jchain.sum(axis=0);den=w.sum()
        jc=total/den;jloo=(total[None,:]-jchain)/(den-w)[:,None];jfit=analysis.fit_connected(times,jc,window)
        fitidx=np.flatnonzero((times>=window[0]-1e-12)&(times<=window[1]+1e-12))
        if len(fitidx)<5:raise ValueError('plateau requires five declared fit points')
        we=(float(times[fitidx[0]]),float(times[fitidx[2]]));wl=(float(times[fitidx[-3]]),float(times[fitidx[-1]]))
        ce=fit(train,valid,ti,vi,we);cl=fit(train,valid,ti,vi,wl)
        gr=[];jr=[];delta=[]
        for i in range(n):
            if i<split:
                ta=sel(group(tc['loo'][i]));vb=valid;ai=ti[:i]+ti[i+1:];bi=vi
            else:
                k=i-split;ta=train;vb=sel(group(vc['loo'][k]));ai=ti;bi=vi[:k]+vi[k+1:]
            g=fit(ta,vb,ai,bi,window);e=fit(ta,vb,ai,bi,we);l=fit(ta,vb,ai,bi,wl);jj=analysis.fit_connected(times,jloo[i],window)
            if any(z.value is None for z in (g,e,l,jj)) or any(z.diagnostics.get('rank')!=rank for z in (g,e,l)):raise ValueError('jackknife fit or metric rank unresolved')
            gr.append(g.value);jr.append(jj.value);delta.append(l.value-e.value)
        def stratse(a):
            a=np.asarray(a);u=a[:split];w=a[split:]
            return float(np.sqrt((len(u)-1)/len(u)*np.sum((u-u.mean())**2)+(len(w)-1)/len(w)*np.sum((w-w.mean())**2)))
        out['gevp']={'status':'CONDITIONAL','E_S':val.value,'se':stratse(gr),'rank':rank,'diagnostics':val.diagnostics}
        if ce.value is not None and cl.value is not None:
            difference=cl.value-ce.value;se=stratse(delta);budget=.2*point['pilot_ej'];bound=abs(difference)+2*se
            out['gevp_plateau']={'status':'CONDITIONAL_PASS' if bound<=budget else 'UNRESOLVED_PLATEAU',
                  'early_gap':ce.value,'late_gap':cl.value,'difference':difference,'se':se,'bound':bound,'budget':budget,'windows':[we,wl]}
        if jfit.value is not None:
            ratios=2*np.asarray(gr)/np.asarray(jr)
            out['DeltaS_J']={'status':'CONDITIONAL_UNCONTROLLED','value':2*val.value/jfit.value,'se':stratse(ratios),
                             'E_S':val.value,'E_J':jfit.value,'method':'weighted retrained stratified whole-chain delete-one'}
    except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:
        out['gevp']['reason']=str(e)
    return out


def numerical_checks(point):
    stored=np.load(point['raw_path']);engine=propagator.Strang2Sym(point['N'],point['g'],point['dt']);checks=[]
    for criterion in ('max_condition','max_cut_logdet_spread'):
        i=int(np.argmax(stored['worst_'+criterion+'_scores']));f=stored['worst_'+criterion+'_fields'][i]
        layers=np.stack([engine.layer(f[k][None])[0] for k in range(point['slices'])])
        r=high_precision.bridge_decimal_check(layers,model.trial_frames(point['N'])[0],bridge_weight=.25)
        checks.append({'criterion':criterion,'chain_id':int(stored['chain_ids'][i]),'result':r})
    return {'status':'EMPIRICALLY_VERIFIED_HIGH_PREC' if all(c['result']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for c in checks) else 'UNRESOLVED_HIGH_PREC','checks':checks,
            'scope':'selected binary64 paths and bridges only; not an all-path error bound'}


def summary_gate(point,ed,primary,half,shallow):
    s=point['summary'];gaps={'phi':('phi_perp',ed.get('phi',{}).get('gap')),'J':('current_J',ed.get('J',{}).get('gap')),
                             'T':('tensor_T',ed.get('T',{}).get('gap'))}
    results={};values={}
    for k,(name,ref) in gaps.items():
        fit=s['fits'].get(name,{});value=fit.get('value');se=fit.get('se');values[k]=(value,se)
        if value is None or se is None or ref is None:results[k]={'status':'UNRESOLVED_FIT'};continue
        bound=abs(value-ref)+2*se;budget=.15*ref
        results[k]={'status':'CONDITIONAL_PASS' if bound<=budget else 'UNRESOLVED_ED_SPECTRUM','value':value,'se':se,'ED':ref,'bound':bound,'budget':budget}
    sm=point['main_subspace']['raw'] if point['N']==4 else primary['gevp'];sv=sm.get('value') if point['N']==4 else sm.get('E_S');ss=sm.get('se');ref=ed.get('S',{}).get('gap');values['S']=(sv,ss)
    if sv is not None and ss is not None and ref is not None:
        bound=abs(sv-ref)+2*ss;budget=.15*ref;results['S']={'status':'CONDITIONAL_PASS' if bound<=budget else 'UNRESOLVED_ED_SPECTRUM','value':sv,'se':ss,'ED':ref,'bound':bound,'budget':budget}
    else:results['S']={'status':'UNRESOLVED_FIT'}
    def compare_points(other):
        if other is None or 'summary' not in other:return {'status':'UNRESOLVED_MISSING_MATCHED_RUN'}
        out={}
        for k,budget in (('energy',.15),('m2',.08)):
            a=s['equal'][k];b=other['summary']['equal'][k]
            out[k]=analysis.compare_control(a['value'],b['value'],a['se'],b['se'],budget=budget)
        spectral={'status':'UNRESOLVED_NO_MATCHED_REANALYSIS'}
        if ('main_subspace' in other and np.allclose(other.get('fit_window',[]),point['fit_window'],atol=1e-12,rtol=0)
                and np.isclose(other.get('training_t0',np.nan),point['training_t0'])
                and np.isclose(other.get('training_td',np.nan),point['training_td'])):
            sc={}
            for k,(name,reference) in gaps.items():
                a=s['fits'].get(name,{});b=other['summary']['fits'].get(name,{})
                if reference and all(z.get('value') is not None and z.get('se') is not None for z in (a,b)):
                    sc[k]=analysis.compare_control(a['value'],b['value'],a['se'],b['se'],budget=.15*reference)
                else:sc[k]={'status':'UNRESOLVED_FIT'}
            a=point['main_subspace']['raw' if point['N']==4 else 'gevp'];b=other['main_subspace']['raw' if point['N']==4 else 'gevp']
            reference=ed.get('S',{}).get('gap')
            if reference and all(z.get('value') is not None and z.get('se') is not None for z in (a,b)):
                sc['S']=analysis.compare_control(a['value'],b['value'],a['se'],b['se'],budget=.15*reference)
            else:sc['S']={'status':'UNRESOLVED_FIT'}
            spectral={'status':'CONDITIONAL_PASS' if all(v['status']=='CONDITIONAL_PASS' for v in sc.values()) else 'UNRESOLVED','channels':sc}
        return {'status':'CONDITIONAL_PASS' if all(x['status']=='CONDITIONAL_PASS' for x in out.values()) else 'UNRESOLVED', 'equal':out,'spectral':spectral}
    dt=compare_points(half);theta=compare_points(shallow)
    d=s['drift'];drift=all(v['z'] is not None and abs(v['z'])<2.5 for v in d.values())
    ed_main=point['ed_main_subspace'];ref=ed.get('S',{}).get('gap');ed_pedestal=False
    if ed_main.get('status')=='AVAILABLE_EXACT_FINITE_THETA' and ref:
        t=np.asarray(ed_main['times'][:-1]);e=np.asarray(ed_main['effective_gaps'],float);lo,hi=point['fit_window'];ix=(t>=lo-1e-12)&(t<=hi+1e-12)
        ed_pedestal=bool(np.any(ix) and np.isfinite(e[ix]).all() and np.max(abs(e[ix]-ref))<=.15*ref)
    control_points=(half,shallow)
    flags={'dt_equal':dt['status']=='CONDITIONAL_PASS','theta_equal':theta['status']=='CONDITIONAL_PASS',
           'dt_spectral':dt.get('spectral',{}).get('status')=='CONDITIONAL_PASS',
           'theta_spectral':theta.get('spectral',{}).get('status')=='CONDITIONAL_PASS',
           'all_channel_plateaux':point['plateau_gate']['status']=='CONDITIONAL_PASS',
           'primary_gevp_plateau':(primary['gevp_plateau']['status']=='CONDITIONAL_PASS') if point['N']==5 else point['plateau_gate']['channels']['singlet']['status']=='CONDITIONAL_PASS',
           'signal_to_noise':(primary['gevp_snr']['status']=='CONDITIONAL_PASS') if point['N']==5 else primary['raw_snr']['status']=='CONDITIONAL_PASS',
           'spectral_ed':all(v['status']=='CONDITIONAL_PASS' for v in results.values()),
           'ed_pedestal':ed_pedestal,'ed_curves':point['ed_curve_gate']['status']=='CONDITIONAL_PASS',
           'ess':s['reweight_ess_fraction']>.85,'drift':drift,
           'autocorrelation':all(v['status']=='CONDITIONAL' for v in s['autocorrelation'].values()),
           'descendant_gls':s['descendant_gls']['status']=='CONDITIONAL_PASS',
           'physical_numerics':point['high_precision']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC',
           'bridge_numerics':point['bridge_high_precision']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC',
           'control_ess':all(q is not None and 'summary' in q and q['summary']['reweight_ess_fraction']>.85 for q in control_points),
           'control_autocorrelation':all(q is not None and 'summary' in q and all(v['status']=='CONDITIONAL' for v in q['summary']['autocorrelation'].values()) for q in control_points),
           'control_plateaux':all(q is not None and q.get('plateau_gate',{}).get('status')=='CONDITIONAL_PASS' for q in control_points),
           'control_physical_numerics':all(q is not None and q.get('high_precision',{}).get('status')=='EMPIRICALLY_VERIFIED_HIGH_PREC' for q in control_points),
           'control_bridge_numerics':all(q is not None and q.get('bridge_high_precision',{}).get('status')=='EMPIRICALLY_VERIFIED_HIGH_PREC' for q in control_points)}
    return {'status':'PASS' if all(flags.values()) else 'UNRESOLVED_REQUIRED_GATES','flags':flags,'spectral_ed':results,
            'dt_control':dt,'theta_control':theta,'descendant_gls':s['descendant_gls'],
            'unimplemented':[]}


def main():
    p=argparse.ArgumentParser();p.add_argument('--n4',type=Path,default=Path('dqcp_v2/validation_turn7_n4.json'))
    p.add_argument('--n5',type=Path,default=Path('dqcp_v2/validation_turn7_n5.json'))
    p.add_argument('--json-output',type=Path,default=Path('dqcp_v2/validation_final.json'))
    p.add_argument('--md-output',type=Path,default=Path('dqcp_v2/VALIDATION_FINAL.md'));args=p.parse_args()
    sources=[json.loads(path.read_text(encoding='utf8')) for path in (args.n4,args.n5) if path.exists()]
    old=json.loads(Path('dqcp_v2/validation_ed_n4_n5.json').read_text(encoding='utf8'))
    doc={'schema':'dqcp-v2-turn7-v1','status':'UNRESOLVED','gate_spec':'dqcp_v2/TURN7_GATE_SPEC.md','points':sources,
         'controls_source':'dqcp_v2/validation_ed_n4_n5.json','N8':'NOT_RUN','gates':{}}
    for point in sources:
        n=point['N'];key=f'N{n}'
        if 'summary' not in point:
            doc['gates'][key]={'status':'UNRESOLVED_INCOMPLETE_SAMPLING','checkpoint_files':point.get('checkpoint_files',[])};continue
        point['fit_window_tau']=point['fit_window'];point['gevp_t0_tau']=point['training_t0'];point['gevp_td_tau']=point['training_td']
        point['bridge_high_precision']=numerical_checks(point)
        for name in ('raw_path','exact_path'):
            q=Path(point[name]);point[name.replace('_path','_sha256')]=hashlib.sha256(q.read_bytes()).hexdigest()
        ed=exact_gaps(n,1.);primary=primary_snr_and_ratio(point)
        try:diag=analyze_ratios(point)
        except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:diag={'status':'UNRESOLVED_DIAGNOSTIC','reason':str(e)}
        point['ed_curve_gate']=compare_ed(point['summary'])
        shallowpath=Path(f'dqcp_v2/validation_turn7_n{n}_shallow.json')
        shallow=json.loads(shallowpath.read_text(encoding='utf8')) if shallowpath.exists() else None
        if shallow is None or 'summary' not in shallow:
            shallow=next((q for q in old['points'] if q['N']==n and q['g']==1 and q['kind']=='base'),None)
        halfpath=Path(f'dqcp_v2/validation_turn7_n{n}_half.json');half=json.loads(halfpath.read_text(encoding='utf8')) if halfpath.exists() else None
        if half and ('summary' not in half or half.get('theta')!=point['theta']):half=None
        for control in (half,shallow):
            if control is not None and 'summary' in control and 'bridge_high_precision' not in control:
                control['bridge_high_precision']=numerical_checks(control)
        point.update({'exact_gap_reference':ed,'primary_analysis':primary,'ratio_diagnostics':diag,
                      'dt_half_control_source':str(halfpath) if half else None,
                      'shallow_theta_control_source':shallow.get('raw_path') if shallow else None,
                      'controls_diagnostics':{k:{'high_precision':v.get('high_precision'),'bridge_high_precision':v.get('bridge_high_precision'),
                         'autocorrelation':v.get('summary',{}).get('autocorrelation'),'ess':v.get('summary',{}).get('reweight_ess_fraction')}
                         for k,v in (('dt_half',half),('shallow',shallow)) if v is not None}})
        doc['gates'][key]=summary_gate(point,ed,primary,half,shallow)
    if len(sources)==2 and all(doc['gates'][f'N{n}']['status']=='PASS' for n in (4,5)):doc['status']='PASS'
    args.json_output.write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    lines=['# Turn 7：聚焦深投影 PQMC 与 ED 验证','',f"**总体状态：{doc['status']}。** 门控预声明见 `TURN7_GATE_SPEC.md`。"
           '留出链 GEVP、有限 Θ ED 与整链留一误差不等于最低态已通过全部控制。','',
           '## 固定耦合深投影结果','',
           '| N | 链 | warmup | 测量/链 | dt | Θ | E ± SE | ED E(Θ) | m² ± SE | ED m²(Θ) | ESS | 总门控 |',
           '|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|']
    for q in sources:
        if 'summary' not in q:
            lines.append(f"| {q['N']} | {q['chains']} | {q['warmup']} | — | {fmt(q['dt'])} | {fmt(q['theta'])} | — | — | — | — | — | INCOMPLETE |")
            continue
        s=q['summary'];e=s['equal']['energy'];m=s['equal']['m2'];gate=doc['gates'][f"N{q['N']}"]
        lines.append(f"| {q['N']} | {q['chains']} | {q['warmup']} | {3*q['block_length']} | {fmt(q['dt'])} | {fmt(q['theta'])} | {fmt(e['value'])} ± {fmt(e['se'])} | {fmt(e['ed'])} | {fmt(m['value'])} ± {fmt(m['se'])} | {fmt(m['ed'])} | {fmt(s['reweight_ess_fraction'])} | {gate['status']} |")
    lines+=['','### 等时结构因子','', '| N | L | QMC ± SE | ED | z |','|---:|---:|---:|---:|---:|']
    for q in sources:
        if 'summary' not in q:continue
        v=q['summary']['equal']['S_L']
        for ell,(value,se,reference,z) in enumerate(zip(v['value'],v['se'],v['ed'],v['z_conditional'])):
            lines.append(f"| {q['N']} | {ell} | {fmt(value)} ± {fmt(se)} | {fmt(reference)} | {fmt(z)} |")
    for q in sources:
        if 'summary' not in q:continue
        n=q['N'];s=q['summary'];r=q['primary_analysis'];ed=q['exact_gap_reference'];gate=doc['gates'][f'N{n}'];lines+=['',f'## N={n} 的单态子空间与门控','']
        lines.append(f"- 主基底：{'(V2,V4)' if n==5 else 'V2'}；训练 t0={fmt(q['training_t0'])}, td={fmt(q['training_td'])}，拟合窗 {q['fit_window']}；另一基底仅作对照。")
        for label,z in (('主基底',q['main_subspace']),('含 V0 基底',q['full_subspace_diagnostic'])):
            for k in ('raw','exp+c','gevp','gevp_diff_diagnostic'):
                w=z.get(k,{});lines.append(f"- {label} {k}: `{w.get('status','UNRESOLVED')}`，E={fmt(w.get('value'))} ± {fmt(w.get('se'))}。")
        lines.append(f"- 主 GEVP 信噪比 `{r['gevp_snr']['status']}`，纯 V2/V4 信噪比 `{r['raw_snr']['status']}`；主 GEVP 双窗平台 `{r['gevp_plateau']['status']}`。")
        lines.append(f"  固定拟合窗逐点 SNR：raw `{_json(r['raw_snr'].get('snr',[]))}`；held-out GEVP `{_json(r['gevp_snr'].get('snr',[]))}`，门槛 2。")
        d=r['DeltaS_J'] if n==5 else q['ratio_diagnostics'].get('raw',{'status':'UNRESOLVED'})
        ratio=d.get('value') if n==5 else d.get('DeltaS_J');ratio_se=d.get('se') if n==5 else d.get('DeltaS_J_se')
        lines.append(f"- {'留出链重训练' if n==5 else 'V2 raw 整链重采样'} ΔS(J): `{d['status']}`，{fmt(ratio)} ± {fmt(ratio_se)}；该值仍须通过所有门控。")
        for label,k in (('主基底','ed_main_subspace'),('含 V0 基底','ed_full_subspace')):
            z=q[k];lines.append(f"- 无噪声有限 Θ ED {label}: `{z['status']}`，有效能隙序列 `{_json(z.get('effective_gaps',[]))}`；同一 ED 数据用于训练和验证，仅作确定性参考。")
        es=ed.get('S',{}).get('gap');ej=ed.get('J',{}).get('gap')
        lines.append('- ED 无限投影低能搜索：'+', '.join(f"E_{k}={fmt(ed.get(k,{}).get('gap'))}" for k in ('phi','J','T','S'))+f"；ΔS(J)={fmt(2*es/ej if es and ej else None)}。有限本征态搜索带重叠阈值。")
        lines.append(f"- 总门控 `{gate['status']}`: `{gate['flags']}`；时间窗或留出链拟合不可匹配时控制为 UNRESOLVED。")
        for label,control in (('dt/2',gate['dt_control']),('浅 Θ',gate['theta_control'])):
            lines.append(f"- {label} 等时控制 `{control['status']}`；谱控制 `{control.get('spectral',{}).get('status','UNRESOLVED')}`。")
            for observable,z in control.get('equal',{}).items():
                lines.append(f"  {observable} 差={fmt(z.get('difference'))} ± {fmt(z.get('se_difference'))}，上界={fmt(z.get('bound'))}，预算={fmt(z.get('budget'))}，`{z['status']}`。")
        lines.append(f"- 后代 GLS `{s['descendant_gls']['status']}`；高精度物理/双桥抽检 `{q['high_precision']['status']}` / `{q['bridge_high_precision']['status']}`。")
        for name,v in s['drift'].items():
            lines.append(f"  {name} B3−B2={fmt(v.get('difference'))} ± {fmt(v.get('se'))} (z={fmt(v.get('z'))})；B3−B1 z={fmt(v.get('B3_minus_B1',{}).get('z'))}。")
        for label,c in q.get('controls_diagnostics',{}).items():
            lines.append(f"  控制 {label}：ESS={fmt(c.get('ess'))}，物理/桥高精度抽检 `{(c.get('high_precision') or {}).get('status','UNRESOLVED')}` / `{(c.get('bridge_high_precision') or {}).get('status','UNRESOLVED')}`。")
        for check in q['high_precision'].get('checked',[]):
            z=check['result'];errs=z.get('max_abs_discrepancy',{})
            lines.append(f"  物理最坏链 {check['criterion']}: `{z['status']}`，最大 QR-Decimal 差 {fmt(max(errs.values()) if errs else None)}，条件数 {fmt(z.get('max_condition'))}，logdet 切面差 {fmt(z.get('max_cut_logdet_spread'))}。")
        for check in q['bridge_high_precision'].get('checks',[]):
            z=check['result'];errs=z.get('log_component_discrepancy',[])
            lines.append(f"  双桥最坏链 {check['criterion']}: `{z['status']}`，三个 log 权重最大 QR-Decimal 差 {fmt(max(errs) if errs else None)}。")
    lines+=['','## 逐锚点有限 Θ 曲线','', '重加权值和整链留一误差；各时间点相关。','']
    for q in sources:
        if 'summary' not in q:continue
        lines += [f"### N={q['N']}",'','| τ | t1 | t2 | 通道 | QMC ± SE | ED | z |','|---:|---:|---:|---|---:|---:|---:|']
        for i,(a,b) in enumerate(q['pairs']):
            for name,v in q['summary']['channels'].items():
                lines.append(f"| {fmt((b-a)*q['dt'])} | {fmt(a*q['dt'])} | {fmt(b*q['dt'])} | {name} | {fmt(v['value'][i])} ± {fmt(v['se'][i])} | {fmt(v['ed'][i])} | {fmt(v['z_conditional'][i])} |")
            v=q['summary']['singlet'];rels=[x for x in (0,2,4) if x<q['N']]
            for k,r in enumerate(rels):
                for h,rh in enumerate(rels):
                    lines.append(f"| {fmt((b-a)*q['dt'])} | {fmt(a*q['dt'])} | {fmt(b*q['dt'])} | V{r},V{rh} | {fmt(v['value'][i][k][h])} ± {fmt(v['se'][i][k][h])} | {fmt(v['ed'][i][k][h])} | {fmt(v['z_conditional'][i][k][h])} |")
        lines.append('')
    lines+=['## 限制','',
            '- 现有 Turn 6 浅投影结果仅用于相同 dt 的等时 Θ 对照；其半步长结果不冒充深投影半步长。',
            '- 确定性 ED 平台先验参与时间窗设计；PQMC 训练和验证链仍分离，且该测试不构成盲预测。',
            '- 双桥权重 ESS 只衡量权重退化；有限样本比值偏差、自相关和热尾均须单独检查。',
            '- 50/70 位抽检是有限所选路径的经验一致性验证，不是全路径严格误差界。',
            '- 未运行 N=8。']
    args.md_output.write_text('\n'.join(lines)+'\n',encoding='utf8');print('report status',doc['status'],flush=True)

if __name__=='__main__':main()
