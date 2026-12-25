"""Compact result tables: no unconstrained/infinite estimates on failed rows."""
from pathlib import Path
from collections import Counter
import json
import math

ROOT=Path(__file__).resolve().parent
PREV=ROOT.parent/'Nle11_stable_spectrum_OPE_20261023'
NAMES={'S0024':'φ','S0098':'T','S0003':'S','S0071':'J','S0013':'τ'}


def outward(center,radius):
    step=10**(math.floor(math.log10(radius))-1) if radius>0 else 1e-10
    decimals=max(0,-round(math.log10(step)))
    shown=round(center,decimals)
    needed=max(shown-(center-radius),(center+radius)-shown)
    error=math.ceil(needed/step-1e-12)*step
    assert shown-error<=center-radius+1e-12 and shown+error>=center+radius-1e-12
    return shown,error,'0.'+'0'*decimals if decimals else '0'


def name(x):
    if not x:return ''
    return x.replace('35p','35′').replace('|L',', L').replace('|P+1', '+').replace('|P-1','−').replace('|b',', b')


def reason(r):
    codes=r['reasons']
    if r['status']=='insufficient_information':
        return f"仅{len(r['ns'])}点，不能检验两个四参数主窗口"
    result=[]
    flags=[
        ('free_p_best_nonconvergent','自由p最优解不支持有限极限'),
        ('free_p_profile_accepts_negative','p容许区间包含负值'),
        ('free_p_profile_accepts_zero','p≈0，截距不识别'),
        ('free_p_profile_hits_search_boundary','p容许区间触及搜索边界'),
        ('F4_shorter_window_nonconvergent','缩窗后自由p失稳'),
        ('F4_predictive_validation_failed','四参数留一预测未通过'),
        ('F4_leave_one_out_nonconvergent','删除单点后自由p失稳'),
        ('model_window_profile_spread_exceeds_5percent','模型/窗口包络超过5%标准'),
        ('fewer_than_two_distinct_fixed_correction_bases','可用修正形式或窗口不足'),
        ('magnitude_limit_includes_negative_values','模长外推容许负值'),
        ('primary_limit_below_unitarity_bound','primary极限违反幺正界'),
        ('F4_window_stability_not_established','四参数窗口稳定性未建立')]
    for code,text in flags:
        if code in codes and text not in result:result.append(text)
    return '；'.join(result[:3]) or '模型/窗口检查未通过'


def run():
    analysis=json.loads((ROOT/'analysis.json').read_text(encoding='utf-8'))
    inputs=json.loads((ROOT/'inputs.json').read_text(encoding='utf-8'))
    source={r['id']:r for r in inputs['series']}
    raw=json.loads((PREV/'raw_stable_catalogue.json').read_text(encoding='utf-8'))
    labels={r['id']:name(r['primary_blind_name']) if r['category']=='P' else name(r['parent_blind_name']) for r in raw['records']}
    stable=[r for r in analysis['results'] if r['stable']]
    sr=[];sf=[]
    for r in stable:
        if r['kind']!='spectrum':continue
        m=r['metadata'];v,e,fmt=outward(r['central'],r['systematic'])
        sr.append([r['id'],m['rep'].replace('35p','35′'),m['L'],'+' if m['P']>0 else '−',m['category'],
                   name(m['parent_blind_name']),m['parent_level'],r['y_N11'],v,e,
                   r['p_F4_by_main_window'].get('5'),r['p_F4_by_main_window'].get('6'),'有限精度条件稳定'])
        sf.append({'row':len(sr)+5,'estimate_format':fmt})
    smap={r['id']:r for r in stable}
    orows=[];of=[]
    # Hermitian reverse channels are one structure, not independent samples.
    reverse_redundant=set()
    if 'O042' in smap and 'O062' in smap:
        f=math.sqrt(14/5)
        a,b=smap['O042'],smap['O062']
        assert abs(b['central']/f-a['central'])<1e-8
        assert abs(b['systematic']/f-a['systematic'])<1e-8
        reverse_redundant.add('O062')
    for r in stable:
        if r['kind']!='OPE' or r['id'] in reverse_redundant:continue
        m=r['metadata'];v,e,fmt=outward(r['central'],r['systematic'])
        x=NAMES.get(m['X_spectrum_id'],m['X_spectrum_id']);z=NAMES.get(m['Z_spectrum_id'],m['Z_spectrum_id'])
        orows.append([r['id']+'/O062' if r['id']=='O042' else r['id'],
                      f"{x} × {m['insertion_label']}插入 → {z}",m['kind'],r['y_N11'],v,e,
                      r['p_F4_by_main_window'].get('5'),r['p_F4_by_main_window'].get('6'),
                      '5–11逐N有副本核对' if len(m['core_copy_checked_Ns'])==5 else m['copy_check'],
                      '路线内条件稳定；跨路线精度未建立' if r['id']=='O042' else '本提取路线条件稳定'])
        of.append({'row':len(orows)+5,'estimate_format':fmt})
    bad=[]
    for r in analysis['results']:
        if r['stable']:continue
        m=r['metadata']
        if r['kind']=='spectrum':
            item=f"{m['rep'].replace('35p','35′')}, L{m['L']}{'+' if m['P']>0 else '−'}"
            lab=m['category'];kind='谱'
        else:
            x=NAMES.get(m['X_spectrum_id'],m['X_spectrum_id']);z=NAMES.get(m['Z_spectrum_id'],m['Z_spectrum_id'])
            item=f"{x} × {m['insertion_label']}插入 → {z}, L_Z={m['rank']}"
            lab=m['kind'];kind='OPE'
        bad.append([r['id'],kind,item,lab,r['y_N11'],'尺寸信息不足' if r['status']=='insufficient_information' else '不可靠',
                    reason(r),f"N{min(r['ns'])}–11",r['p_F4_by_main_window'].get('5'),r['p_F4_by_main_window'].get('6')])
    bad.sort(key=lambda row:(row[1],row[5],row[0]))
    notes=[
        ['输入范围','沿用上一轮筛选的80条原始谱、66个OPE通道；没有在看拟合结果后改选样本。'],
        ['结果数量','3条谱通过；2条有方向OPE记录对应1个φ插入三点结构。103条未通过稳定性，38条尺寸信息不足。'],
        ['“稳定”的含义','在本次保留模型、N窗口、参数搜索域及5%精度操作标准下条件稳定；不等于真实连续极限已获保证。'],
        ['固定模型','a+b/N；a+b/N+c/N²；a+b/√N；a+b/√N+c/N。'],
        ['自由指数模型','a+b/N^p，以及指定的a+b/N+c/N^p。每个窗口和交叉验证训练折重新估计p。'],
        ['p搜索与退化','预定有界signed-p扫描并按需要扩域；不是对全实数p的数学穷尽。稳定合流基处理p≈0和1，p=1包含log(N)/N连续闭包。'],
        ['窗口','比较N5/6/7/8–11并仅使用已通过身份核查的数据；不同参数数目按残差自由度筛选窗口。'],
        ['自由度','残差自由度≥2进入主比较；自由度1仅诊断且可否决；自由度0仅插值，不作为可靠性或误差证据。'],
        ['四参数窗口验证','须至少两个主窗口通过；所以只有N5–11七点完整的数据有资格通过此严格检验。五/六点标尺寸信息不足。'],
        ['预测检查','留一交叉验证RMS及留出N11误差≤0.25×近期三步差分幅度中位数+数值/副本尺度下限。'],
        ['参数profile','使用RMS≤2×最优RMS+绝对尺度下限的等残差集合，并计入每个p下线性系数的容许区间；不是概率置信区间。'],
        ['非收敛分支','四参数p容许集合包含负p、p≈0退化或触及搜索边界时不报稳定极限；不靠固定p或大误差掩盖。'],
        ['系统误差','保留模型/窗口/profile与留一诊断截距的包络中点及半宽，并加入观测副本传播；表中向外圆整。δsys不是1σ。'],
        ['精度标准','系统包络半宽≤5%×max(|中点|,|N11值|,观测范围)；这是明示的精度筛选阈值。'],
        ['标准敏感性','其余检查相同时，1%/5%/10%标准分别保留0/5/12条有方向记录；5条对应主表4项。'],
        ['p列的含义','p列为两个四参数主窗口的最优值，不是共同精确修正指数。三条谱的p容许区间较宽，未精确定出。'],
        ['OPE归一化','沿用v0.3.4的λ_iso及相位；O042为5×5→14约定。未重新翻转S，也未换算bootstrap约定。'],
        ['OPE反向去重','O062/O042=√(14/5)，逐N及外推均一致；O062只作共轭复核，不平均当独立数据。'],
        ['OPE路线范围','稳定OPE表仅指φ插入提取路线。T插入路线O014同属VVT结构，换算模型范围与主表相容，但未通过5%精度标准；跨路线完整系统误差尚未建立。'],
        ['后裔谱','三条稳定谱均为D，使用原始能级独立外推，没有施加父子整数间距，也没有用KK平均能量替代。'],
        ['未通过表','只给N11数值和失败原因，不给不可靠的∞中心值。尺寸不足不表示物理上不存在连续极限。'],
        ['误差范围的限制','未观测高阶修正、未提供的耦合调优误差及单来源OPE的额外约定误差，不包含在已量化的系统包络保证中。'],
        ['来源与核验','v0.3.4冻结数据；先前身份筛选结果；本轮完整拟合、方法协议、源码SHA与独立高精度审核均保留。']]
    payload=dict(sheets=[
        dict(name='稳定谱',title='N≤11 条件稳定的谱外推',note='δsys为模型与窗口系统包络，不是1σ；数值向外圆整。',kind='spectrum',
             headers=['谱ID','SO(5)表示','L','宇称','P/D','父primary','后裔级数','Δ_N11','Δ_∞','δ_sys',
                      'p：N5–11','p：N6–11','判定'],rows=sr,widths=[12,15,7,8,8,31,12,14,14,14,14,14,30],estimate_formats=sf),
        dict(name='稳定OPE',title='φ插入路线：VV→T 的条件外推',note='λ_iso(5×5→14)；反向记录已去重，不代表跨插入路线完全稳定。',kind='ope',
             headers=['通道ID','提取路线','系数类型','λ_N11','λ_∞','δ_sys','p：N5–11','p：N6–11','副本核对','判定'],
             rows=orows,widths=[20,29,24,15,15,15,15,15,30,48],estimate_formats=of),
        dict(name='未通过',title='未报告连续极限的条目',note='不可靠与尺寸信息不足分别标注；不填∞数值。',kind='failed',
             headers=['ID','类别','谱或提取路线','分类/相位','N11数值','状态','主要原因','可用尺寸','p：N5–11','p：N6–11'],
             rows=bad,widths=[13,10,42,27,15,18,74,14,15,15]),
        dict(name='拟合说明',title='模型、窗口与系统误差定义',kind='notes',headers=['项目','说明'],rows=notes,widths=[30,120])])
    (ROOT/'result_tables.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print('Stable spectrum:',len(sr),'independent extraction groups:',len(orows),'unreported:',len(bad))


if __name__=='__main__':run()
