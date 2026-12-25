from pathlib import Path
from collections import Counter
import json,hashlib,math
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'N12_blind_dual_gate_20261025'
LABEL={'primary':'P','descendant':'D','mixed_primary_descendant':'混合/待定',
 'nonprimary_partial_family_coverage':'非P（父族部分覆盖）','nonprimary_no_family_coverage':'非P（父族未覆盖）',
 'unclassifiable_unguarded':'待定（缺守护）','unclassifiable_not_KK_source':'待定（非KK源）'}
def clean(x):
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [clean(v) for v in x]
 if isinstance(x,np.integer):return int(x)
 if isinstance(x,np.bool_):return bool(x)
 if isinstance(x,np.floating):x=float(x)
 if isinstance(x,float) and not math.isfinite(x):return None
 return x
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def t(x):return '' if pd.isna(x) else str(x).replace('35p','35′')
def load(folder,name):
 f=pd.read_csv(folder/name);return f[f.N==12].set_index('phys_level_key',drop=False) if 'raw_levels' in name else f

def run():
 frames={tag:load(ROOT/f'runs/gate{tag}','raw_levels_classified.csv') for tag in ('090','085')}
 old={tag:load(OLD/f'runs/gate{tag}','raw_levels_classified.csv') for tag in ('090','085')}
 a,b=frames['090'],frames['085'];assert set(a.index)==set(b.index)==set(old['090'].index)
 assert a.guarded.all() and b.guarded.all()
 order=a.sort_values(['Delta','C2','L','P']).index.tolist()
 ids={key:f'N12-{i:03d}' for i,key in enumerate(order,1)}
 counts={tag:dict(Counter(f.cls)) for tag,f in frames.items()}
 rows=[];threshold_rows=[];old_rows=[]
 for key in order:
  x,y=a.loc[key],b.loc[key]
  assert x.energy==y.energy and x.w_primary==y.w_primary and x.w_descendant==y.w_descendant
  parent=y if y.cls=='descendant' else x if x.cls=='descendant' else None
  row=[ids[key],x.block,t(x.rep),int(x.L),'+' if x.P>0 else '−',float(x.Delta),LABEL[x.cls],LABEL[y.cls],
   float(x.w_primary),float(x.w_descendant),'有' if x.guarded else '无',t(parent.parent_blind_name) if parent is not None else '',
   float(parent.parent_level) if parent is not None else None,float(parent.parent_weight) if parent is not None else None]
  rows.append(row)
  if x.cls!=y.cls:threshold_rows.append(row)
  prior=old['090'].loc[key]
  if prior.cls!=x.cls:
   old_rows.append([ids[key],x.block,t(x.rep),int(x.L),'+' if x.P>0 else '−',float(x.Delta),LABEL[prior.cls],LABEL[x.cls],
     float(prior.w_primary),float(x.w_primary),float(prior.w_descendant),float(x.w_descendant)])
 assert len(rows)==264 and len(threshold_rows)==11 and len(old_rows)==21
 p=pd.read_csv(ROOT/'runs/gate090/primaries_per_N.csv');p=p[p.N==12]
 assert len(p)==112 and int(p.in_window.sum())==76
 invariants={f:sha(ROOT/'runs/gate090'/f)==sha(ROOT/'runs/gate085'/f) for f in ['primary_modes_all_copies.csv','primaries_per_N.csv','family_spans.csv','primary_tracks.csv','normalization_constants.csv']}
 assert all(invariants.values())
 rawheaders=['ID','扇区','SO(5)表示','L','宇称','Δ_N12','0.90分类','0.85分类','w_primary','w_descendant','KK守护','最大父族候选','级数','父族权重']
 rawwidths=[14,15,17,7,8,15,28,28,16,17,13,35,9,16]
 overview=[]
 for cls in ['primary','descendant','mixed_primary_descendant','nonprimary_partial_family_coverage','nonprimary_no_family_coverage','unclassifiable_unguarded']:
  overview.append([LABEL[cls],int((old['090'].cls==cls).sum()),counts['090'].get(cls,0),int((old['085'].cls==cls).sum()),counts['085'].get(cls,0)])
 overview.extend([['合计',264,264,264,264],['缺守护的窗内原始态',35,0,35,0],['KK模式（全部窗口）',106,112,106,112],['KK模式（Δ≤6.25）',70,76,70,76]])
 prows=[[t(r.rep),int(r.L),'+' if r.P>0 else '−',float(r.Delta),float(r.sigma_Delta),float(r.kappa),float(r.dominant_weight),r.block,t(r.blind_name)] for r in p[p.in_window].sort_values('Delta').itertuples()]
 deficit=pd.read_csv(ROOT/'runs/gate090/raw_levels_classified.csv');deficit=deficit[deficit.N==12]
 summary={'scope':'new mainchain integer spectrum only; blind OPE pending fresh fullQ',
  'N12_raw_levels':264,'counts':counts,'threshold_changed':len(threshold_rows),'changed_vs_old090':len(old_rows),
  'old18_unguarded_090_new_classes':dict(Counter(a.loc[k].cls for k in old['090'].index if old['090'].loc[k].cls=='unclassifiable_unguarded')),
  'all_window_levels_guarded':True,'kappa_threshold':0.042169650342858224,
  'KK_modes':112,'KK_modes_in_window':76,'threshold_invariant_files':invariants,
  'OPE_blind_recontraction_complete':False,'fullQ_job_submitted':False,'fullQ_deferred_by_user':True,
  'parent_below_gate':{tag:int(((f.cls=='descendant')&(f.parent_weight<cut)).sum()) for tag,f,cut in [('090',a,.9),('085',b,.85)]},
  'ids':ids}
 notes=[
  ['范围','新3889主链；N12三个整数扇区(0,0)/(0,1)/(0,2)，L0–3源，Δ≤6.25。不是所有SO(5)扇区的完整谱。'],
  ['谱已完成','264个窗内原始态均有完整KK守护；结构性缺信息的unknown为0，但混合/父族未定仍不强行标P或D。'],
  ['旧18个缺守护态','新0.90下分为P2、D5、混合8、父族部分覆盖2、父族未覆盖1；缺边补齐后没有沿用旧unknown标签。'],
  ['窗口外的守护限制','(0,0)L3的C2=14仍无守护源；其两态Δ约6.311和6.443，均在本表Δ≤6.25范围外，不提升为P。'],
  ['两个门槛','0.90/0.85是原始本征态在P/D子空间中的权重阈值；κ阈值及N6–10池保持0.042169650342858224。'],
  ['父族候选','D依据联合后裔子空间。最大父族列只是候选：0.90有62/160个D最大父族权重<0.90；0.85有55/167个<0.85。'],
  ['模式与原始态','112个KK模式中76个在本窗口内，可能是本征态混合；不等于55/59个原始P能级。σΔ是模式能量展宽。'],
  ['程序盲','沿用v0.3.5原始谱步骤2–4，只有独立谱输出适配器；未调用解盲、未读论文数值/标签。'],
  ['旧数据回归','只读内存导出器在旧shadow的30个文件逐字节复现；谱适配器7个输出与旧完整流程逐字节一致。'],
  ['数值门','单元测试通过；N12重算44个生产K²通道，最大相对差4.06e−15、守护ID零错配；独立审查通过。'],
  ['宇称','直接复用3675，主链24个L≤3 block/target窗口1072态；三个L4守护target没有物理宇称逐行认证，不声明L4分类。'],
  ['OPE未纳入','用户已明确选择本次只交付谱，暂不提交fullQ；旧5537绑定shadow，未冒充新fullQ或盲重收缩结果。'],
  ['半整数','3663的half L0–3窗口和3675匹配可作生产核验；本轮没有N12 half独立KK盲分析，不补造其P/D。'],
  ['代码兼容','N12 ope3 v0.2.3与v0.2.7的完整运行路径一致，差异是half_only选项；相关依赖SHA已复核。'],
  ['fullQ后处理状态','只保留本地后处理方案；用户明确暂不提交，未上传或提交任何新集群作业。'],
  ['集群操作','本轮只读元数据/轻量KK检查点并流回本地；Julia关闭startup、history与compiled-module写入，未加载大本征向量。'],
  ['执行环境','Python3.10.12、numpy2.2.6、pandas2.3.3，本地Windows；不是历史Linux二进制/BLAS环境。'],
  ['来源','3889 KK、3675 parity、3663定标/生产参考；本地新导出、运行MANIFEST及独立审核均保留。']]
 sheets=[
  dict(name='分类汇总',title='N12新主链谱盲分析：双门槛与旧版比较',note='本次仅交付谱；混合与父族未定仍保留。不提交fullQ作业。',kind='summary',headers=['分类或项目','旧0.90','新0.90','旧0.85','新0.85'],rows=overview,widths=[38,15,15,15,15]),
  dict(name='11个门槛变化',title='新主链0.90→0.85的11个分类变化',kind='levels',headers=rawheaders,rows=threshold_rows,widths=rawwidths),
  dict(name='21个守护变化',title='旧shadow→新主链：0.90下的21个标签变化',note='只列分类变化，不包括仅投影权重改变的行。',kind='oldchanges',headers=['ID','扇区','表示','L','宇称','Δ_N12','旧分类','新分类','旧wP','新wP','旧wD','新wD'],rows=old_rows,widths=[14,15,17,7,8,15,28,28,16,16,16,16]),
  dict(name='N12全部谱',title='新主链264个原始能级',note='P/D权重达标者按门槛标记；其余保持混合/父族待定。',kind='levels',headers=rawheaders,rows=rows,widths=rawwidths),
  dict(name='KK primary模式',title='新主链窗内76个KK primary模式',kind='modes',headers=['表示','L','宇称','Δ_mode','σ_Δ','κ','主态权重','扇区','轨迹标识'],rows=prows,widths=[17,8,9,15,16,16,16,16,36]),
  dict(name='说明',title='分析范围、守护与尚缺的fullQ',kind='notes',headers=['项目','说明'],rows=notes,widths=[31,120])]
 (ROOT/'comparison.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
 (ROOT/'workbook_payload.json').write_text(json.dumps(clean({'sheets':sheets}),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
 print(json.dumps(clean({k:summary[k] for k in ['counts','threshold_changed','changed_vs_old090','old18_unguarded_090_new_classes']}),ensure_ascii=True))

if __name__=='__main__':run()
