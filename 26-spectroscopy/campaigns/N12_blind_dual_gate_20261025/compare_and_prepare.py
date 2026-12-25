"""Summarize two independently executed blind runs; never reads unblind data."""
from pathlib import Path
from collections import Counter
import json,math,hashlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
PACKAGE=ROOT.parent.parent/'fuzzy sphere计算优化/analysis/N12_Lle3_preliminary_20261025'
LABELS={'primary':'P','descendant':'D','mixed_primary_descendant':'混合',
    'nonprimary_partial_family_coverage':'非P（父族部分覆盖）',
    'nonprimary_no_family_coverage':'非P（父族未覆盖）',
    'unclassifiable_unguarded':'无法分类（缺守护）','unclassifiable_not_KK_source':'无法分类（非KK源）'}
ROUTES={'phi':'φ','S':'S','T':'T'}

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def clean(v):
    if isinstance(v,dict):return {str(k):clean(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [clean(x) for x in v]
    if isinstance(v,(np.integer,)):return int(v)
    if isinstance(v,(np.bool_,)):return bool(v)
    if isinstance(v,(np.floating,)):v=float(v)
    if isinstance(v,float) and not math.isfinite(v):return None
    return v
def label(v):return LABELS.get(v,v)
def rname(v):return str(v).replace('35p','35′')
def text(v):return '' if pd.isna(v) else str(v)
def parent_text(v):return text(v).replace('35p','35′').replace('|L',',L').replace('|P+1','+').replace('|P-1','−').replace('|b',',b')

def run():
    manifests={};raws={};all_raws={};gates={}
    for tag in ('090','085'):
        path=ROOT/'runs'/('gate'+tag)
        m=json.loads((path/'MANIFEST.json').read_text(encoding='utf-8'))
        for f,h in m['outputs'].items():assert sha(path/f)==h,(tag,f)
        for f,h in m['code'].items():assert sha(ROOT/'source_snapshot'/f)==h,(tag,f)
        assert m['python'].startswith('3.10.12') and m['numpy']=='2.2.6' and m['pandas']=='2.3.3'
        manifests[tag]=m
        frame=pd.read_csv(path/'raw_levels_classified.csv')
        all_raws[tag]=frame
        raws[tag]=frame[frame.N==12].set_index('phys_level_key',drop=False)
        gates[tag]=json.loads((path/'gates.json').read_text(encoding='utf-8'))
    assert set(raws['090'].index)==set(raws['085'].index)
    assert manifests['090']['input_files_sha256']==manifests['085']['input_files_sha256']
    assert gates['090']['kappa_threshold']==gates['085']['kappa_threshold']
    order=raws['090'].sort_values(['Delta','C2','L','P']).index.tolist()
    ids={key:f'N12-{i:03d}' for i,key in enumerate(order,1)}
    counts={tag:dict(Counter(frame.cls)) for tag,frame in raws.items()}
    invariant_names=['family_spans.csv','primaries_per_N.csv','primary_modes_all_copies.csv',
        'primary_tracks.csv','ope_rows_integer_exact.csv','ope_rows_stageB_exact.csv',
        'ope_rows_half_production.csv','ope_curves.csv','normalization_constants.csv','cg_table.csv',
        'convention_factors.csv','stageB_primaries.csv','tracking_sensitivity.csv']
    invariants={f:sha(ROOT/'runs/gate090'/f)==sha(ROOT/'runs/gate085'/f) for f in invariant_names}
    assert all(invariants.values()),invariants
    p=pd.read_csv(ROOT/'runs/gate090/primaries_per_N.csv');p=p[p.N==12]
    curves=pd.read_csv(ROOT/'runs/gate090/ope_curves.csv');curves=curves[curves.lambda_iso_N12.notna()].copy()
    curves85=pd.read_csv(ROOT/'runs/gate085/ope_curves.csv');curves85=curves85[curves85.lambda_iso_N12.notna()].copy()
    keycols=['source','route','rank','X_track','Z_track']
    curves85=curves85.set_index(keycols)
    exact=pd.read_csv(ROOT/'runs/gate090/ope_rows_integer_exact.csv')
    exact=exact[(exact.N==12)&exact.publishable].copy()
    exact['_priority']=exact.sector.map(lambda x:0 if x=='s0_s0' else 2 if x=='s1_s1_ext' else 1)
    selected=exact.sort_values('_priority',kind='stable').drop_duplicates(['route','rank','X_track','Z_track']).set_index(['route','rank','X_track','Z_track'])
    data=[];changed=[]
    for key in order:
        a=raws['090'].loc[key];b=raws['085'].loc[key]
        assert a.Delta==b.Delta and a.w_primary==b.w_primary and a.w_descendant==b.w_descendant
        assert a.guarded==b.guarded
        lead=b if b.cls=='descendant' else a if a.cls=='descendant' else None
        par=parent_text(lead.parent_blind_name) if lead is not None else ''
        lev=float(lead.parent_level) if lead is not None and pd.notna(lead.parent_level) else None
        pw=float(lead.parent_weight) if lead is not None else None
        row=[ids[key],a.block,rname(a.rep),int(a.L),'+' if a.P>0 else '−',float(a.Delta),
             label(a.cls),label(b.cls),float(a.w_primary),float(a.w_descendant),'有' if a.guarded else '无',par,lev,pw]
        data.append(row)
        if a.cls!=b.cls:changed.append(row)
    assert len(data)==264 and len(changed)==14
    changes=Counter(f'{raws["090"].loc[k].cls} -> {raws["085"].loc[k].cls}' for k in order if raws['090'].loc[k].cls!=raws['085'].loc[k].cls)
    summary={
        'pipeline_version':'0.3.5','N':12,'Delta_max':6.25,'L_source_max':3,
        'raw_level_count':len(data),'class_counts':counts,'class_transition_counts':dict(changes),
        'changed_levels':len(changed),'unchanged_levels':len(data)-len(changed),
        'kappa_threshold':gates['090']['kappa_threshold'],'KK_modes':len(p),
        'KK_modes_in_Delta_window':int(p.in_window.sum()),'OPE_curves_with_N12':len(curves),
        'unchanged_output_files':invariants,
        'parent_candidate_support':{tag:{'descendants':int((f.cls=='descendant').sum()),
             'best_parent_below_raw_gate':int(((f.cls=='descendant')&(f.parent_weight<(0.9 if tag=='090' else 0.85))).sum())}
            for tag,f in raws.items()},
        'N12_ope_regression_rows':758,'total_ope_regression':gates['090']['ope_regression'],
        'guarded_false':{tag:int((~f.guarded).sum()) for tag,f in raws.items()},
        'new_P':[ids[k] for k in order if raws['090'].loc[k].cls!='primary' and raws['085'].loc[k].cls=='primary'],
        'new_D':[ids[k] for k in order if raws['090'].loc[k].cls!='descendant' and raws['085'].loc[k].cls=='descendant'],
        'new_D_without_guard':[ids[k] for k in order if raws['090'].loc[k].cls!='descendant' and raws['085'].loc[k].cls=='descendant' and not raws['085'].loc[k].guarded],
        'new_D_best_parent_below_085':sum(1 for k in order if raws['090'].loc[k].cls!='descendant' and raws['085'].loc[k].cls=='descendant' and raws['085'].loc[k].parent_weight<.85),
        'run_manifests_sha256':{tag:sha(ROOT/'runs'/('gate'+tag)/'MANIFEST.json') for tag in raws},
        'raw_id_map':ids,'unblind_run':False,'cluster_modified':False,
        'scope_status':'partial N12 coverage, version-pinned local Windows blind analysis'}
    (ROOT/'comparison.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

    overview_rows=[]
    for cls in ['primary','descendant','mixed_primary_descendant','nonprimary_partial_family_coverage','nonprimary_no_family_coverage','unclassifiable_unguarded']:
        overview_rows.append([label(cls),counts['090'].get(cls,0),counts['085'].get(cls,0),counts['085'].get(cls,0)-counts['090'].get(cls,0)])
    overview_rows.append(['合计',264,264,0])
    overview_rows += [['保持原分类',250,250,0],['KK primary模式（全部窗口）',len(p),len(p),0],
                     ['KK primary模式（Δ≤6.25）',int(p.in_window.sum()),int(p.in_window.sum()),0],
                     ['缺KK守护的原始能级',summary['guarded_false']['090'],summary['guarded_false']['085'],0],
                     ['D中最大父族权重未达各自门槛',summary['parent_candidate_support']['090']['best_parent_below_raw_gate'],summary['parent_candidate_support']['085']['best_parent_below_raw_gate'],None]]
    primary_rows=[[rname(r.rep),int(r.L),'+' if r.P>0 else '−',float(r.Delta),float(r.sigma_Delta),
                   float(r.kappa),float(r.dominant_weight),r.block,text(r.blind_name)]
                  for r in p[p.in_window].sort_values('Delta').itertuples()]
    ope_rows=[]
    for r in curves.sort_values(['route','X_blind_name','rank','Z_blind_name']).itertuples():
        k=tuple(getattr(r,c) for c in keycols)
        v85=float(curves85.loc[k,'lambda_iso_N12'])
        assert float(r.lambda_iso_N12)==v85
        q=selected.loc[(r.route,r.rank,r.X_track,r.Z_track)]
        selected_value=abs(float(q.lambda_blind)) if r.phase_convention=='magnitude_non_zonal_sector' else float(q.lambda_blind)
        assert abs(selected_value-float(r.lambda_iso_N12))<1e-12
        ope_rows.append([ROUTES[r.route],r.X_blind_name,r.Z_blind_name,int(r.rank),float(r.lambda_iso_N12),v85,0.,
            '有符号' if str(r.phase_convention).startswith('signed') else '仅模长',q.sector])
    coverage=pd.read_csv(PACKAGE/'04_summary/N12_sector_coverage.csv')
    coverage_rows=[]
    for r in coverage.itertuples():
        sector=r.sector.replace('(','').replace(')','').split(',');block=f's{sector[0]}_s{sector[1]}'
        a=raws['090'][(raws['090'].block==block)&(raws['090'].L==r.L)]
        b=raws['085'][(raws['085'].block==block)&(raws['085'].L==r.L)]
        missing=text(r.missing_edges_L)
        if missing and isinstance(r.missing_edges_L,(int,float,np.integer,np.floating)) and float(r.missing_edges_L).is_integer():
            missing=str(int(r.missing_edges_L))
        complete_guard_delta=float(r.guard_Delta) if pd.notna(r.guard_Delta) and not missing else None
        missing_display=f'L{int(r.L)}→L{missing}' if missing else ''
        coverage_rows.append([r.sector,int(r.L),r.kk_source,int(r.window_states),float(r.Delta_min),float(r.Delta_max_window),
             complete_guard_delta,missing_display,len(a),
             int((a.cls=='primary').sum()),int((b.cls=='primary').sum()),int((a.cls=='descendant').sum()),int((b.cls=='descendant').sum()),
             int(a.cls.str.startswith('unclassifiable').sum()),int(b.cls.str.startswith('unclassifiable').sum())])
    notes=[
      ['运行','v0.3.5源码快照，Python3.10.12/numpy2.2.6/pandas2.3.3，Windows隔离环境；不是历史Linux二进制/BLAS环境。'],
      ['程序盲流程','两配置在执行前固定；本轮程序未运行解盲或读取论文数值/标签，没有对照论文调整判据。'],
      ['两标准含义','0.90和0.85是原始本征态在primary/descendant子空间的投影权重门槛，不是κ阈值或统计概率。'],
      ['κ不变','κ阈值仍为0.042169650342858224，池仍N6–10；两门槛的KK模式、家族、跟踪、OPE及归一化均未改变。'],
      ['分类优先级','有守护且wP达标先判P；否则总后裔子空间wD达标判D；之后才判无守护及非P/混合。'],
      ['缺边不补造','(0,0)L3仍缺L3→L4：35个能级无完整KK守护，两个门槛均不判P；D可由已有父族生成元像支持。'],
      ['无守护标签变化','原0.90下18个未分类态全部保留；0.85下其中3个总wD达标转D，余15个仍无法分类，不是补齐了守护边。'],
      ['父族与D的区别','D依据联合后裔子空间权重，父primary列仅为最大权重候选。父族权重未达门槛不否定D，也不能据此称唯一父族已确定。'],
      ['父族支持不足','0.90的152个D中56个最大父族权重<0.90；0.85的162个D中52个<0.85。10个新D有9个最大父族权重<0.85。'],
      ['覆盖','仅N12整数(0,0)/(0,1)/(0,2)三个扇区、L0–3源窗口；部分L4仅作守护target，不是完整L4谱。没有half12。'],
      ['KK模式与原始谱','70个窗口内KK primary模式可能混合多个本征态，不等于0.90/0.85下53/57个原始P能级；σΔ是模式能量展宽而非统计误差。'],
      ['OPE','λ_iso按原流程约定；有符号与仅模长分列。原始态P/D门槛改变不重定义KK模式，180条N12曲线两组数值完全相同。'],
      ['回归门','单元测试通过；全N5–12 K²共1099通道通过，N12为40通道、最大相对差5.31e−15，守护ID零错配。'],
      ['相位/矩阵元','N12检查27条窗口gauge边；OPE总18497/18497行匹配，其中N12为758行。回归比较me1/me2模长，不认证任意非对角相位。'],
      ['独立验收','两组264条逐copy及物理能级重分类与独立规则重放完全一致；输出、源码、输入SHA已核验。'],
      ['局限','输入仍是N12部分shadow数据；本次没有补算缺边，没有做新的系统外推，也没有把自动1/N拟合当作可靠连续极限。'],
      ['来源','N12_Lle3_preliminary_20261025数据包；source_snapshot与gate090/gate085配置；两份盲运行MANIFEST和独立核验。']]
    spec_headers=['ID','扇区','SO(5)表示','L','宇称','Δ_N12','0.90分类','0.85分类','w_primary','w_descendant','KK守护','最大父族候选','级数','父族权重']
    payload={'sheets':[
        {'name':'分类汇总','title':'N12 盲分析：0.90 与 0.85 权重门槛','note':'同一组264个原始能级；只改变分类权重门槛。','kind':'summary','headers':['分类或项目','门槛0.90','门槛0.85','变化'],'rows':overview_rows,'widths':[42,15,15,15]},
        {'name':'14个变化','title':'N12 分类发生变化的14个能级','note':'父族列为最大候选；总D权重达标不代表唯一父族已确定。','kind':'levels','headers':spec_headers,'rows':changed,'widths':[14,15,16,7,8,14,28,28,15,16,13,36,9,15]},
        {'name':'N12全部能级','title':'N12 原始本征能级与双门槛判定','note':'缺完整守护的行保留，并明确标注；不把KK模式平均能量替代原始Δ。','kind':'levels','headers':spec_headers,'rows':data,'widths':[14,15,16,7,8,14,28,28,15,16,13,36,9,15]},
        {'name':'KK primary模式','title':'N12 窗口内的70个KK primary模式','note':'两门槛完全相同；KK primary子空间由固定κ判据定义。','kind':'modes','headers':['表示','L','宇称','Δ_mode','σ_Δ','κ','主态权重','扇区','轨迹标识'],'rows':primary_rows,'widths':[17,8,9,15,16,16,16,16,36]},
        {'name':'N12 OPE','title':'N12 精确重收缩的OPE曲线','note':'λ_iso，X × 插入 → Z；两门槛不改变算符向量或归一化，差值为零。','kind':'ope','headers':['插入','X轨迹','Z轨迹','球谐阶数','λ_iso 0.90','λ_iso 0.85','差值','相位','取值扇区'],'rows':ope_rows,'widths':[11,34,34,13,18,18,16,14,24]},
        {'name':'扇区覆盖','title':'N12 三个整数扇区的源窗口及判定覆盖','note':'L4仅作为部分守护target；缺边行不列完整守护Δ，原始窗口guard字段不等于完整KK守护。','kind':'coverage','headers':['扇区','L','KK源','窗口态数','Δ最小','Δ最大','完整守护Δ','缺边','能级数','P 0.90','P 0.85','D 0.90','D 0.85','未分类0.90','未分类0.85'],'rows':coverage_rows,'widths':[13,8,35,13,14,14,16,25,12,12,12,12,12,16,16]},
        {'name':'说明','title':'判据、数据覆盖与验收','kind':'notes','headers':['项目','说明'],'rows':notes,'widths':[30,120]}]}
    (ROOT/'workbook_payload.json').write_text(json.dumps(clean(payload),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(clean({'counts':counts,'changes':dict(changes),'modes_in_window':int(p.in_window.sum()),'OPE_N12':len(curves)}),ensure_ascii=True))

if __name__=='__main__':run()
