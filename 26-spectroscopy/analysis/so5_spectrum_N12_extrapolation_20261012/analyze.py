"""Matched raw-spectrum N6..11 versus N6..12 continuum diagnostics.
No diagonalization. Preserve running-coupling path and raw/projection distinction.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, json, hashlib, math, re
import numpy as np

BASE=Path(__file__).resolve().parent;IN=BASE/'inputs';OUT=BASE/'results';OUT.mkdir(exist_ok=True)
def read(p,delimiter=','):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,rows):
    if not rows:return
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,cols);w.writeheader();w.writerows(rows)
checks=[]
def check(name,err,tol):
    assert err<=tol,(name,err,tol)
    checks.append(dict(check=name,error=float(err),tolerance=float(tol),status='passed'))
oldinp=IN/'old/inputs';oldres=IN/'old/results'
for name,h in json.loads((oldres/'input_sha256.json').read_text()).items():check('old_input_SHA:'+name,0 if sha(oldinp/name)==h else 1,0)
old=read(oldres/'identity_and_sensitivity.csv');assert len(old)==88
levels=defaultdict(dict)
for r in read(oldres/'channel_levels.csv'):levels[r['key']][int(r['n'])]=r
n12=read(IN/'n12_tables/spectrum_all.csv');assert len(n12)==291
n12summary=json.loads((IN/'n12_summary.json').read_text());alpha=n12summary['alpha_current'];e0=n12summary['vacuum_energy']
for r in n12:check('N12_calibration:'+r['state_key'],abs(float(r['Delta'])-alpha*(float(r['energy'])-e0)),1e-12)

def group(rs):
    bins=defaultdict(list)
    for r in rs:bins[(r['c2'],r['L'])].append(r)
    out={}
    for key,rows in bins.items():
        rows=sorted(rows,key=lambda r:r['energy']);clusters=[]
        for r in rows:
            if not clusters or abs(r['energy']-clusters[-1][0]['energy'])>1e-8:clusters.append([r])
            else:clusters[-1].append(r)
        out[key]=[dict(energy=float(np.mean([r['energy'] for r in c])),rows=c) for c in clusters]
    return out
new_rows=[dict(c2=int(r['C2']),L=int(r['L']),energy=float(r['energy']),source=r) for r in n12 if int(r['L'])<=2]
newgroups=group(new_rows)
fullold={};restricted={}
for n,name in [(10,'n10_corrected_raw.tsv'),(11,'n11_gstar_raw.tsv')]:
    rows=read(oldinp/name,'\t')
    rr=[dict(c2=round(float(r['C2_expectation'])),L=int(r['L']),energy=float(r['energy']),source=r) for r in rows]
    fullold[n]=group(rr);restricted[n]=group([r for r in rr if (int(r['source']['sA']),int(r['source']['sB'])) in [(0,0),(0,1)]])
ceilings={block:max(float(r['energy']) for r in n12 if r['block']==block) for block in {r['block'] for r in n12 if int(r['L'])<=2}}
safe12=min(ceilings.values())-1e-8
anchor_keys={'C2=0|L=0|r=001','C2=3|L=1|r=001','C2=0|L=2|r=001'}
named={'C2=2|L=0|r=001':'phi','C2=0|L=0|r=002':'S','C2=5|L=0|r=001':'T14',
 'C2=5|L=0|r=003':'T14 higher candidate','C2=2|L=1|r=003':'L1 vector candidate','C2=2|L=0|r=003':'L0 vector mixed candidate'}
projected=read(IN/'n12_tables/KK_projected_states.csv')
membership=[];included=[];excluded=[];points=[]
def keyparts(k):return tuple(map(int,re.match(r'C2=(\d+)\|L=(\d+)\|r=(\d+)',k).groups()))
for oldrow in old:
    key=oldrow['key'];c2,L,ordinal=keyparts(key);ch=(c2,L);fail=[];max_oldprefixdiff=0.
    for n in (10,11):
        full=fullold[n].get(ch,[]);sub=restricted[n].get(ch,[])
        if len(sub)<ordinal:fail.append(f'N{n}_same_subgroup_rank_missing')
        elif len(full)<ordinal:fail.append(f'N{n}_full_rank_missing')
        else:
            err=max(abs(a['energy']-b['energy']) for a,b in zip(full[:ordinal],sub[:ordinal]));max_oldprefixdiff=max(max_oldprefixdiff,err)
            if err>1e-8:fail.append(f'N{n}_same_subgroup_prefix_mismatch')
    vals=newgroups.get(ch,[]);state=None
    if len(vals)<ordinal:fail.append('N12_rank_absent')
    else:
        state=vals[ordinal-1];en=state['energy'];d=alpha*(en-e0)
        gap=min((abs(en-v['energy']) for j,v in enumerate(vals) if j!=ordinal-1),default=float('inf'))
        if en>=safe12:fail.append('N12_above_common_six_block_window')
        if d>5.5+1e-8:fail.append('N12_above_preexisting_Delta5p5_gate')
        if gap<.02:fail.append('N12_nearby_same_C2_L_level')
    row=dict(key=key,c2=c2,L=L,ordinal=ordinal,old_tier=oldrow['tier'],old_cross_model_width=float(oldrow['cross_model_envelope_width']),
        old_same_subgroup_prefix_max_error=max_oldprefixdiff,N12_delta=alpha*(state['energy']-e0) if state else None,
        N12_min_gap_E=gap if state and math.isfinite(gap) else None,status='excluded' if fail else 'included_raw_order_statistic',reason=';'.join(fail))
    membership.append(row)
    if fail:excluded.append(row);continue
    check('old_prefix_match:'+key,max_oldprefixdiff,1e-8)
    included.append((oldrow,state,row))
    for n in range(6,12):
        r=levels[key][n];points.append(dict(key=key,n=n,g=float(r['g']),c2=c2,L=L,ordinal=ordinal,energy=float(r['energy']),Delta=float(r['delta']),
           gap_E=float(r['same_channel_gap_E']) if r['same_channel_gap_E'] and math.isfinite(float(r['same_channel_gap_E'])) else None,source_ids=r['source_ids'],physical_parity=r['v4_parities'],
           identity_semantics='pooled_raw_C2_L_energy_order_not_cross_N_wavefunction_identity'))
    points.append(dict(key=key,n=12,g=n12summary['g'],c2=c2,L=L,ordinal=ordinal,energy=state['energy'],Delta=row['N12_delta'],gap_E=gap if math.isfinite(gap) else None,
        source_ids=';'.join(v['source']['state_key'] for v in state['rows']),physical_parity='unmeasured',identity_semantics='two_subgroup_raw_C2_L_energy_order'))
assert len(included)==85 and len(excluded)==3

def fit(ns,ys,model):
    ns=np.array(ns,float);y=np.array(ys,float)
    x=ns**(-.5 if model=='sqrtN' else -1)
    A=np.column_stack([np.ones(len(ns)),x]+([x*x] if model=='quadraticN' else []))
    c,_,rank,sv=np.linalg.lstsq(A,y,rcond=None);res=y-A@c
    assert len(ns)-len(c)>=1 and rank==len(c) and np.isfinite(c).all()
    return dict(intercept=float(c[0]),coef1=float(c[1]),coef2=float(c[2]) if len(c)==3 else None,
        n_points=len(ns),dof=len(ns)-len(c),rss=float(res@res),rmse=float(np.sqrt(np.mean(res**2))),max_residual=float(max(abs(res))),condition_number=float(sv[0]/sv[-1]))
def predict(f,n,model):return f['intercept']+f['coef1']*n**(-.5 if model=='sqrtN' else -1)+(f['coef2']/n**2 if model=='quadraticN' else 0)
fitrows=[];comparisons=[];kkmatches=[];core=[]
for oldrow,state,member in included:
    key=oldrow['key'];c2,L,ordinal=keyparts(key);ds={n:float(levels[key][n]['delta']) for n in range(6,12)};ds[12]=member['N12_delta'];ff={};env={}
    for top in (11,12):
        variants=[]
        for model in ('linearN','quadraticN','sqrtN'):
            param=3 if model=='quadraticN' else 2
            for start in (6,7,8):
                ns=list(range(start,top+1));f=fit(ns,[ds[n] for n in ns],model);ff[(top,model,start)]=f
                fitrows.append(dict(key=key,top_n=top,model=model,start_n=start,omitted_n=None,sizes=';'.join(map(str,ns)),**f));variants.append((model,f['intercept']))
                for omit in ns:
                    sub=[n for n in ns if n!=omit]
                    if len(sub)<param+1:continue
                    loo=fit(sub,[ds[n] for n in sub],model)
                    fitrows.append(dict(key=key,top_n=top,model=model,start_n=start,omitted_n=omit,sizes=';'.join(map(str,sub)),**loo));variants.append((model,loo['intercept']))
        env[top]=dict(low=min(v for _,v in variants),high=max(v for _,v in variants),width=max(v for _,v in variants)-min(v for _,v in variants),
             invlow=min(v for m,v in variants if m!='sqrtN'),invhigh=max(v for m,v in variants if m!='sqrtN'))
    check('replay_old_linear:'+key,abs(ff[(11,'linearN',6)]['intercept']-float(oldrow['Nle11_linear_intercept'])),1e-10)
    check('replay_old_sqrt:'+key,abs(ff[(11,'sqrtN',6)]['intercept']-float(oldrow['Nle11_sqrt_intercept'])),1e-10)
    check('replay_old_envelope_low:'+key,abs(env[11]['low']-float(oldrow['cross_model_envelope_low'])),1e-9)
    check('replay_old_envelope_high:'+key,abs(env[11]['high']-float(oldrow['cross_model_envelope_high'])),1e-9)
    candidates=[]
    for raw in state['rows']:
        r=raw['source'];block=r['block'];scope='extended_full_scalar' if L==0 and c2 in (0,2,5) and block.startswith('s0_s0') else ('current_prefix10' if block=='s0_s1_L1' else 'main_prefix10')
        for p in projected:
            if p['scope']==scope and abs(float(p['threshold'])-.25)<1e-12 and int(p['L'])==L and int(p['C2'])==c2 and int(p['dominant_raw_index'])==int(r['original_index']):
                # The subgroup is explicit in scope. main is s0_s0, current is s0_s1.
                if scope=='main_prefix10' and not block.startswith('s0_s0'):continue
                pdelta=float(p['Delta']);res=float(p['energy_mixing_residual']);purity=float(p['dominant_weight'])
                ev=dict(key=key,block=block,raw_index=int(r['original_index']),raw_Delta=ds[12],projected_Delta=pdelta,Delta_projection_shift=pdelta-ds[12],
                  scope=scope,projected_key=p['state_key'],sigma_E=res,dominant_weight=purity,raw_K2=float(r['raw_K2']) if r['raw_K2'] else None,
                  projected_K2=float(p['K2_expectation']),lowering_window_status=r['lowering_window_status'],
                  energy_window_candidate=res<=.05 and purity>=.90 and r['lowering_window_status']=='complete_saved_lowering_window',physical_parity='unmeasured')
                candidates.append(ev);kkmatches.append(ev)
    stablekk=any(r['energy_window_candidate'] for r in candidates)
    oldidentity=(bool(oldrow['v4_exact_sector_track']) and oldrow['N11_physical_parity'] in ('+','-') and oldrow['N11_physical_parity']==oldrow['v4_parity'])
    oldprimary=oldidentity and oldrow['N6to10_K_primary_supported']=='True'
    f11=ff[(11,'linearN',6)];f12=ff[(12,'linearN',6)];sq11=ff[(11,'sqrtN',6)];sq12=ff[(12,'sqrtN',6)];q11=ff[(11,'quadraticN',6)];q12=ff[(12,'quadraticN',6)]
    loo12=[r['intercept'] for r in fitrows if r['key']==key and r['top_n']==12 and r['model']=='linearN' and r['start_n']==6 and r['omitted_n'] is not None]
    row=dict(key=key,label=named.get(key,'calibration anchor' if key in anchor_keys else key),c2=c2,L=L,ordinal=ordinal,
        Delta_N11=ds[11],Delta_N12=ds[12],finite_size_shift=ds[12]-ds[11],pred_N12_from_old_linear=predict(f11,12,'linearN'),
        N12_forecast_error=ds[12]-predict(f11,12,'linearN'),inf_Nle11_linear=f11['intercept'],inf_Nle12_linear=f12['intercept'],linear_intercept_shift=f12['intercept']-f11['intercept'],
        inf_Nle11_quadratic=q11['intercept'],inf_Nle12_quadratic=q12['intercept'],quadratic_intercept_shift=q12['intercept']-q11['intercept'],
        inf_Nle11_sqrt=sq11['intercept'],inf_Nle12_sqrt=sq12['intercept'],sqrt_intercept_shift=sq12['intercept']-sq11['intercept'],
        cross_model_low_Nle11=env[11]['low'],cross_model_high_Nle11=env[11]['high'],cross_model_width_Nle11=env[11]['width'],
        cross_model_low_Nle12=env[12]['low'],cross_model_high_Nle12=env[12]['high'],cross_model_width_Nle12=env[12]['width'],
        envelope_width_shift=env[12]['width']-env[11]['width'],linear_minus_sqrt_Nle12=f12['intercept']-sq12['intercept'],
        late_N8to12_linear_shift=ff[(12,'linearN',8)]['intercept']-f12['intercept'],full_linear_LOO_max_shift=max(abs(v-f12['intercept']) for v in loo12),
        linear_rmse_Nle11=f11['rmse'],linear_rmse_Nle12=f12['rmse'],is_anchor=key in anchor_keys,old_tier=oldrow['tier'],
        old_identity_supported=oldidentity,old_primary_supported=oldprimary,N12_KK_energy_window_candidate=stablekk,N12_physical_parity='unmeasured',
        candidate_status='conditional_old_primary_plus_N12_KK_candidate' if oldprimary and stablekk and key not in anchor_keys else
           'calibration_anchor_not_independent' if key in anchor_keys else 'raw_order_statistic_only_or_unstable_KK',
        matching_scope='raw_C2_L_rank_same_subgroup_prefix_checked_at_N10_N11_not_cross_N_eigenvector_identity')
    comparisons.append(row)
    if key in named:core.append(row)

counts=[]
for cutoff in (.05,.10,.20,.50):
    for top in (11,12):
        rr=[r for r in comparisons if not r['is_anchor'] and r[f'cross_model_width_Nle{top}']<=cutoff]
        counts.append(dict(width_cutoff=cutoff,top_n=top,common_order_statistics_including_anchors=sum(r[f'cross_model_width_Nle{top}']<=cutoff for r in comparisons),
            independent_order_statistics=len(rr),old_identity_supported=sum(r['old_identity_supported'] for r in rr),
            old_primary_and_N12_KK_candidate=sum(r['old_primary_supported'] and r['N12_KK_energy_window_candidate'] for r in rr),
            interpretation='width_is_model_window_LOO_sensitivity_not_confidence_interval'))

n5=[]
snapshot=read(oldinp/'n5_n10_core_input_snapshot.csv');n5source=next(r for r in snapshot if r['nm']=='5')
for key,col in [('C2=2|L=0|r=001','delta_phi'),('C2=0|L=0|r=002','delta_s'),('C2=5|L=0|r=001','delta_t')]:
    ds={n:float(levels[key][n]['delta']) for n in range(6,12)};ds[12]=next(r['Delta_N12'] for r in comparisons if r['key']==key);ds[5]=float(n5source[col])
    for model in ('linearN','quadraticN','sqrtN'):
        f5old=fit(list(range(5,12)),[ds[n] for n in range(5,12)],model);f5new=fit(list(range(5,13)),[ds[n] for n in range(5,13)],model)
        f6new=fit(list(range(6,13)),[ds[n] for n in range(6,13)],model)
        n5.append(dict(key=key,label=named[key],model=model,inf_N5to11=f5old['intercept'],inf_N5to12=f5new['intercept'],N12_inclusion_shift=f5new['intercept']-f5old['intercept'],
            inf_N6to12=f6new['intercept'],N5_inclusion_shift=f5new['intercept']-f6new['intercept'],g5_rounded=.86429,status='named_core_only_conditional_rounded_g5'))

stable_old=[r for r in comparisons if not r['is_anchor'] and r['cross_model_width_Nle11']<=.10]
stable_joint=[r for r in comparisons if not r['is_anchor'] and r['cross_model_width_Nle12']<=.10]
for name,rr in [('matching_audit',membership),('excluded',excluded),('spectrum_points',points),('comparison_all',comparisons),('core_comparison',core),('stable_old_width0p1',stable_old),('stable_joint_width0p1',stable_joint),('fit_variants',fitrows),('N12_KK_matching',kkmatches),('stability_thresholds',counts),('N5_core_sensitivity',n5),('verification',checks)]:save(name,rr)
save('input_manifest',[dict(relative_path=p.relative_to(IN).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(IN.rglob('*')) if p.is_file()])
summary=dict(status='passed_matched_raw_spectrum_extrapolation',old_candidates=88,matched=85,excluded=excluded,
    source_points=len(points),fits=len(fitrows),verification_checks=len(checks),conservative_N12_energy_frontier=safe12,conservative_N12_Delta_frontier=alpha*(safe12-e0),
    primary_candidates_with_old_identity_and_N12_KK=[r['key'] for r in comparisons if r['candidate_status']=='conditional_old_primary_plus_N12_KK_candidate'],
    core=core,threshold_counts=counts,N12_coupling=n12summary['g'],scope='running_gN_pseudocritical_sequence_N6to11_vs_N6to12',
    warnings=['No N12 physical parity or cross-N wavefunction matching','No pooled-rank substitution by KK mode number',
      'K2<=0.25 and sigmaE<=0.05, dominance>=0.9 are candidate diagnostics','N12 only two subgroup sectors; ordering completeness is conditional',
      'Vacuum/current/stress anchors are excluded from independent stability counts','N5 named-core sensitivity only, N4 unavailable','Envelopes are nonstatistical model/window/LOO sensitivity ranges'])
(OUT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
(BASE/'workbook_data.json').write_text(json.dumps(dict(summary=summary,comparison=comparisons,core=core,stable_old=stable_old,stable_joint=stable_joint,points=points,matching=membership,
     kk=kkmatches,counts=counts,n5=n5,fits=fitrows,checks=checks),ensure_ascii=False,allow_nan=False),encoding='utf-8')

def tab(rows,cols):
    def fmt(v):return '—' if v is None else f'{v:.8g}' if isinstance(v,float) else str(v).replace('|','/')
    return '\n| '+' | '.join(x[1] for x in cols)+' |\n| '+' | '.join('---' for _ in cols)+' |\n'+'\n'.join('| '+' | '.join(fmt(r.get(k)) for k,label in cols)+' |' for r in rows)+'\n'
report=['# N≤11 与加入 N=12 的谱外推比较','',
  '主比较为 N=6–11 与 N=6–12，使用此前同一随 N 调耦合的伪临界路径，Δ=2(E−E₀)/(EJ−E₀)。本轮只读既有谱并做本地最小二乘，没有新求谱或集群任务。',
  '旧 N10/11 生产谱来源标为 v0.0.3 冻结版，N12 为 v0.0.5。本比较沿用项目验收的 SO(5) DQCP 哈密顿量和归一化兼容性，不将源码版本号相同作为要求；本轮没有额外做两个生产版本之间 H matvec 的等价性重验。',
  '## 可比性与稳定谱的范围','',
  '旧分析 88 项中，85 项能接入本次 N=12：在 N=10、11 将 18 块限制到与 N=12 相同的 (0,0)/(0,1)、L≤2 六块后，它们都从最低能开始逐秩吻合；N12 同样通过 Δ≤5.5、同通道最小原始能隙≥0.02 的既定门槛。',
  f'N12 六块保守完整能窗为 E<{safe12:.15g}，对应 Δ<{alpha*(safe12-e0):.12g}。本次新增 L3 不与旧 L≤2 数据混拟。缺失的三个 C2=8 项单独列出，不补零：',
  tab(excluded,[('key','缺失项'),('reason','原因')]),
  '这 85 项是共同扇区内的原始能量序统计量，不代表 85 个认证 primary。N12 真实宇称与跨 N 波函数指纹缺失；N10/11 的扇区一致性不能单独证明 N12 未算扇区永远不会出现不同表示或排序。',
  '## 主候选结果','',
  '下表使用原始能量谱做拟合；旧/新均无权重，以 1/N 的线性截距为主展示。高阶项的候选标签保留条件性。',
  tab(core,[('label','候选'),('Delta_N11','Δ11'),('Delta_N12','Δ12'),('inf_Nle11_linear','∞：N≤11'),('inf_Nle12_linear','∞：N≤12'),('linear_intercept_shift','变化'),('N12_forecast_error','N12 旧预测偏差')]),
  '## 旧稳定谱的固定集合比较','',
  '用此前跨模型包络宽≤0.10 定义数值较稳定的谱序量，先固定 N≤11 的10个独立项，再检查加入 N12 后的变化。这样不会只挑本次拟合后变好的项。另输出新筛选集合，二者身份等级均独立保留。',
  tab(stable_old,[('key','旧稳定谱序量'),('Delta_N12','Δ12'),('inf_Nle11_linear','旧∞'),('inf_Nle12_linear','新∞'),('linear_intercept_shift','截距变化'),('cross_model_width_Nle12','新包络宽')]),
  '## 模型、窗口与非统计敏感性','',
  '逐谱量分别拟合 a+b/N、a+b/N+c/N²、a+b/√N；起始窗口 N=6、7、8，终点 N=11 或12。所有拟合和逐点留一均至少保留一个残差自由度。输出截距、系数、残差、条件数、窗口漂移和留一漂移。',
  f'本地 {len(checks)} 项核对全部通过，其中逐项重新算出旧 N≤11 的线性、平方根模型及包络上下界，与原输出一致。',
  tab(core,[('label','候选'),('inf_Nle12_linear','1/N 截距'),('inf_Nle12_quadratic','1/N+1/N² 截距'),('inf_Nle12_sqrt','1/√N 截距'),('cross_model_width_Nle11','旧包络宽'),('cross_model_width_Nle12','新包络宽')]),
  '包络是规定的模型、窗口、留一所得截距的最小与最大值，不是概率置信区间。加入一个点使某些线性结果稳定，并不能自动解决模型变量选择。尤其 S 的 1/N 与 1/√N 差异仍需单独判断。',
  '## 全部共同谱的稳定性门槛','',
  '在相同的 85 项上比较，避免将缺失的 C2=8 项混入旧/新计数差。真空、current、stress 为标定或调耦合控制，不计额外谱信息。扣除这三个控制后的82项也不是统计独立的样本。数值稳定与 primary 身份支持分开记录。',
  tab(counts,[('width_cutoff','包络宽门槛'),('top_n','最大 N'),('independent_order_statistics','扣除标定态的谱序量'),('old_identity_supported','旧身份支持'),('old_primary_and_N12_KK_candidate','回顾性旧证据+N12 KK')]),
  '最后一列在两个截止尺寸都使用 N12 KK 证据，是回顾性的共同样本比较。新稳定集合是描述性筛选，不是预注册的独立预测检验；固定旧稳定集合的逐项比较另表给出。',
  '## KK 与原始谱的连接','',
  'KK 仅以 block、原始 index、主导权重连接到原始态。稳定候选诊断沿用 σE≤0.05，另要求主导权重≥0.9 和完整下降目标窗；这只是明确的筛选，不是 primary 认证。N12 投影后的混合能量没有替换原始 Δ 进入主拟合。',
  '最关键的例子：singlet 原始 r=3 的 Δ12≈5.001866，KK mode=3 的 Δ12≈5.303409，不能按序号匹配；T14 原始 r=3 与 KK mode=2 的小能量差是混合诊断，不是允许静默替换的理由。',
  tab([r for r in kkmatches if r['key'] in named],[('key','原始秩'),('raw_Delta','原始 Δ12'),('projected_Delta','投影 Δ12'),('sigma_E','σE'),('dominant_weight','主导权重'),('energy_window_candidate','满足候选诊断')]),
  '## N=5 敏感性','',
  'N=5 沿用以前仅命名核心态的条件快照，g5 只有五位小数。不把它扩展到85项全谱，不将N4混入。',
  tab([r for r in n5 if r['model']=='linearN'],[('label','核心态'),('inf_N5to11','N5–11 ∞'),('inf_N5to12','N5–12 ∞'),('inf_N6to12','N6–12 ∞'),('N5_inclusion_shift','纳入 N5 的变化')]),
  '## 交付与复现','',
  'results/comparison_all.csv 保存全部85项的旧/新外推、模型差和身份状态；spectrum_points.csv 保存595个输入点；fit_variants.csv 包含所有窗口和留一拟合；N12_KK_matching.csv 保留投影诊断；matching_audit.csv 和 excluded.csv 保留筛选依据。',
  'inputs/ 是本次固定快照，results/input_manifest.csv 记录 SHA256。运行 analyze.py 即可重做数值部分。后续图和工作簿以这些新生成结果为输入，不调用旧工作簿的硬编码数据源。','']
(BASE/'REPORT.md').write_text('\n'.join(report),encoding='utf-8')
print(json.dumps(dict(matched=len(included),excluded=len(excluded),fits=len(fitrows),checks=len(checks),core=[{k:r[k] for k in ['label','inf_Nle11_linear','inf_Nle12_linear','linear_intercept_shift','cross_model_width_Nle11','cross_model_width_Nle12']} for r in core],thresholds=counts),ensure_ascii=False,indent=2))
