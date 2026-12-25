"""Category tables with explicitly limited finite-size extrapolation errors.

Only the final PDF is intended for delivery. The internal JSON is provenance.
"""
from pathlib import Path
from collections import Counter
import hashlib
import json
import math
import re
import sys

import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from pypdf import PdfReader

from raw_tracking import build_catalogue
from systematic_fits import extrapolate, verify, MODELS

ROOT=Path(__file__).resolve().parent
SRC=ROOT.parent/'results/blind_v1_20261021'
OUT=ROOT/'output'
OUT.mkdir(exist_ok=True)
(ROOT/'internal').mkdir(exist_ok=True)
PATH=OUT/'SO5_systematic_category_tables.pdf'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((SRC/'MANIFEST.json').read_text(encoding='utf-8'))
assert all(sha(SRC/name)==s for name,s in manifest['outputs'].items())
assert verify()

raw_records,raw_audit=build_catalogue(SRC)
prim=pd.read_csv(SRC/'primaries_per_N.csv')
modes=pd.read_csv(SRC/'primary_modes_all_copies.csv')
tracks=pd.read_csv(SRC/'primary_tracks.csv')
curves=pd.read_csv(SRC/'ope_curves.csv')
rows=pd.read_csv(SRC/'ope_rows_reattached.csv')
td=tracks.set_index('track_id').to_dict('index')
pm={(int(r.N),r.track_id):r for r in prim.itertuples() if isinstance(r.track_id,str)}
mc={k:g.Delta.to_numpy(float) for k,g in modes.groupby('phys_id')}
mode_gate={k:bool(g.stable_kappa_x3.all() and g.in_window.all()) for k,g in modes.groupby('phys_id')}
ALIASES={'5|L0|P-1|b1':'φ','1|L0|P+1|b2':'S','14|L0|P+1|b1':'T',
         '10|L1|P+1|b1':'J','1|L2|P+1|b1':'stress','1|L0|P+1|b1':'1'}

def name(tid):
    s=td[tid]['blind_name']
    if s in ALIASES:return ALIASES[s]
    rep,L,P,b=s.rsplit('|',3)
    rep=rep.replace('35p','35′').replace('C2=15{84|154}','{84|154}').replace('C2=20{231|91}','{231|91}')
    return f'{rep}[{L[1:]}{"+" if P=="P+1" else "−"},{b[1:]}]'

for r in raw_records:
    r['eps_raw']=dict(r['eps'])
    r['eps_basis']={n:0. for n in r['Ns']}
    if r['category']=='P':
        # Raw energy is the Table-VI observable. Explicitly include the observed
        # raw-versus-KK-projected choice as sensitivity, never solver noise.
        for n in r['Ns_fit']:
            mode=pm[(n,r['primary_track'])]
            differences=np.abs(mc[mode.phys_id]-r['values'][n])
            r['eps_basis'][n]=float(max(differences))
            r['eps'][n]=r['eps_raw'][n]+r['eps_basis'][n]
    fixed=None
    if r['category']=='P':
        blind=td[r['primary_track']]['blind_name']
        fixed={'1|L0|P+1|b1':0.,'10|L1|P+1|b1':2.,'1|L2|P+1|b1':3.}.get(blind)
    r['fit']=extrapolate(r['values'],r['eps'],r['Ns_fit'],fixed=fixed)
    r['flag_short']=''
    if r['fit']['limited']:r['flag_short']+='L'
    if set(r['Ns'])!=set(r['Ns_fit']):r['flag_short']+='†'
    if r['fit']['fixed']:r['flag_short']+='C'
    if r['rep'].startswith('C2='):r['flag_short']+='r'

keys=['namespace','route','rank','X_track','Z_track']
used=rows[rows.X_track.notna()&rows.Z_track.notna()&rows.normalization_status.eq('ok')&
          rows.physical_publication_allowed.astype(str).eq('True')&np.isfinite(rows.lambda_iso_blind)].copy()
groups={k:g for k,g in used.groupby(keys)}
zero_status={'proved_PH_even_projection_zero','parity_forbidden_numerical_residual','Bose_forbidden_numerical_residual'}
ope_records=[]
ope_excluded=[]
for i,c in enumerate(curves.to_dict('records'),1):
    k=tuple(c[x] for x in keys)
    g=groups[k]
    oid=f'O{i:04d}'
    if c['X_blind_name']=='1|L0|P+1|b1' or c['Z_blind_name']=='1|L0|P+1|b1':
        ope_excluded.append((oid,'identity_normalization_or_orthogonality'));continue
    if not g.value_status.eq('numerical_value').any():
        ope_excluded.append((oid,'zero_or_residual_only'));continue
    signed=c['phase_convention']=='signed_unique_invariant'
    conflict=False
    for n,h in g.groupby('N'):
        v=h.lambda_iso_blind.to_numpy(float)
        threshold=max(1e-8,1e-6*float(np.max(np.abs(v))))
        if signed and np.any(v>threshold) and np.any(v< -threshold):conflict=True
    if conflict:
        ope_excluded.append((oid,'signed_copy_conflict'));continue
    values={int(n):float(np.median(h.lambda_iso_blind)) for n,h in g.groupby('N')}
    eps={int(n):float(np.max(np.abs(h.lambda_iso_blind-values[int(n)]))) for n,h in g.groupby('N')}
    assert all(abs(values[n]-c[f'lambda_iso_N{n}'])<1e-8*max(1,abs(values[n])) for n in values)
    tids=[c['X_track'],c['Z_track']]
    if any(td[t]['any_ambiguous'] for t in tids):
        ope_excluded.append((oid,'external_track_ambiguous'));continue
    def eligible(n):
        if n not in values:return False
        if any((n,t) not in pm or not pm[(n,t)].in_window or not pm[(n,t)].stable_kappa_x3 or not mode_gate[pm[(n,t)].phys_id] for t in tids):return False
        h=g[g.N.eq(n)]
        if not h.value_status.isin(['numerical_value','numerical_near_zero']).any():return False
        # A certified zero in one component cannot be averaged with a finite
        # coefficient from another component and called an invariant estimate.
        if h.value_status.isin(zero_status).any() and abs(values[n])>1e-8:return False
        return True
    if not all(eligible(n) for n in [7,8,9,10]):
        ope_excluded.append((oid,'missing_or_unstable_external_or_zero_conflict'));continue
    fit_ns=[7,8,9,10]
    for n in [6,5]:
        if eligible(n):fit_ns.insert(0,n)
        else:break
    hfit=g[g.N.isin(fit_ns)]
    match='E' if (hfit.X_match.eq('exact_mode')&hfit.Z_match.eq('exact_mode')).all() else '~'
    f=extrapolate(values,eps,fit_ns)
    flags=match+('L' if f['limited'] else '')+('s' if signed else '')
    if set(values)!=set(fit_ns):flags+='†'
    if not signed and f['central']<0:flags+='!'
    if f['central']-f['systematic']<=0<=f['central']+f['systematic']:flags+='0'
    c.update(id=oid,values=values,eps=eps,Ns_fit=fit_ns,fit=f,flags=flags,match=match,
             X_name=name(c['X_track']),Z_name=name(c['Z_track']),signed=signed)
    ope_records.append(c)

ope_audit={'included':len(ope_records),'by_match':dict(Counter(r['match'] for r in ope_records)),
           'by_namespace':dict(Counter(r['namespace'] for r in ope_records)),
           'exclusion_counts':dict(Counter(x[1] for x in ope_excluded)),
           'excluded':ope_excluded,'signed_copy_conflicts':[x[0] for x in ope_excluded if x[1]=='signed_copy_conflict']}
assert len(ope_audit['signed_copy_conflicts'])==3

BENCH_SPECS=[('φφT','integer_KK',0,'14|L0|P+1|b1',1.),
             ('φφS','integer_KK',0,'1|L0|P+1|b2',1/np.sqrt(5)),
             ('φφJ','half_projected_local',1,'10|L1|P+1|b1',1/np.sqrt(2)),
             ('φφstress','integer_KK',2,'1|L2|P+1|b1',1/(np.sqrt(5)*2*np.sqrt(2)))]
bench=[]
for channel,ns,q,z,fac in BENCH_SPECS:
    candidates=[r for r in ope_records if r['namespace']==ns and r['route']=='phi' and r['rank']==q and
                r['X_blind_name']=='5|L0|P-1|b1' and r['Z_blind_name']==z]
    assert len(candidates)==1,channel
    r=candidates[0]
    f=extrapolate({n:v*fac for n,v in r['values'].items()},{n:v*fac for n,v in r['eps'].items()},r['Ns_fit'])
    bench.append(dict(channel=channel,values={n:v*fac for n,v in r['values'].items()},fit=f,flags=r['flags'],
                      Ns_fit=r['Ns_fit'],id=r['id']))

def serial(v):
    if isinstance(v,dict):return {str(k):serial(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [serial(x) for x in v]
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,float) and not np.isfinite(v):return None
    return v

analysis={'protocol':{'models':MODELS,'windows':['5-10','6-10','7-10'],
                      'minimum_residual_dof':2,'reference':'M1 on available class-valid suffix intersect N6-10',
                      'systematic':'max_q(abs(intercept_q-intercept_ref)+sum_i(abs(h_qi)*observed_radius_i))',
                      'LOO':'all single-point deletions retaining >=2 residual dof',
                      'residual_error':'OLS intercept SE, descriptive only; not a confidence level',
                      'spectrum_center':'raw eigenlevel Delta for all classes',
                      'primary_observed_radius':'raw-copy spread plus largest observed raw-vs-projected-mode difference',
                      'OPE_observed_radius':'same namespace, same finite-N physical curve component spread about frozen median',
                      'unknowns':'unobserved projection/vector and asymptotic-model errors unbounded'},
          'raw_audit':raw_audit,'ope_audit':ope_audit,'spectrum':raw_records,'ope':ope_records,'benchmark':bench,
          'source_manifest_sha256':sha(SRC/'MANIFEST.json')}
(ROOT/'internal/systematic_analysis.json').write_text(json.dumps(serial(analysis),ensure_ascii=False,allow_nan=False,indent=1),encoding='utf-8')

print(json.dumps({'spectrum':raw_audit['category_counts'],'OPE':{k:v for k,v in ope_audit.items() if k not in ['excluded']},
                  'benchmarks':[{ 'channel':r['channel'],'a':r['fit']['central'],'residual':r['fit']['se_residual'],
                                  'systematic':r['fit']['systematic'],'models':r['fit']['models']} for r in bench]},ensure_ascii=False,indent=2))

# --------------------------- printable category tables -----------------------
for face,file in [('Body','times.ttf'),('Bold','timesbd.ttf')]:
    pdfmetrics.registerFont(TTFont(face,'C:/Windows/Fonts/'+file))
pdfmetrics.registerFont(TTFont('CN','C:/Windows/Fonts/msyh.ttc'))
pdfmetrics.registerFont(TTFont('CNBold','C:/Windows/Fonts/msyhbd.ttc'))
pdfmetrics.registerFontFamily('CN',normal='CN',bold='CNBold',italic='CN',boldItalic='CNBold')
W,H=landscape(A4); M=28
INK=HexColor('#182c3b');MUTED=HexColor('#53616a');LIGHT=HexColor('#edf2f5');AMBER=HexColor('#855624')

def cn_text(text):
    # Microsoft YaHei lacks several Unicode mathematical sub/superscripts.
    # Keep notation readable and searchable instead of emitting .notdef boxes.
    text=str(text).replace('10⁻⁶','10^(-6)').replace('10⁻³','10^(-3)').replace('R⁻²','R^(-2)')
    return text.translate(str.maketrans({'₀':'0','₁':'1','₂':'2','⁻':'−','⁶':'6','³':'3'}))

def nfmt(x,d=3):
    if x is None or not np.isfinite(x):return '—'
    if abs(x)<.5*10**(-d):x=0.
    return f'{x:.{d}f}'

def valfmt(x):
    if x is None or not np.isfinite(x):return '—'
    if x==0:return '0'
    if abs(x)<.001 or abs(x)>=100:return f'{x:.1e}'
    return f'{x:.4f}'

def resultfmt(f):
    if f['fixed']:return f'{f["central"]:g} [C]'
    a,r,s=f['central'],f['se_residual'],f['systematic']
    # Two bracketed errors with explicit scientific values prevent rounding a
    # small residual descriptor away when systematic sensitivity is much larger.
    return nfmt(a,4), f'r={valfmt(r)}; s={valfmt(s)}'

class Book:
    def __init__(self):
        self.c=canvas.Canvas(str(PATH),pagesize=(W,H),invariant=1)
        self.c.setTitle('SO(5) systematic spectrum and OPE category tables')
        self.c.setAuthor('Frozen blind-PD v0.1.0; systematic table analysis v2')
        self.page_no=0;self.started=False;self.overflows=[];self.printed=[]
    def page(self,title,subtitle,bookmark=None):
        if self.started:self.footer();self.c.showPage()
        self.started=True;self.page_no+=1
        if bookmark:self.c.bookmarkPage(bookmark);self.c.addOutlineEntry(title,bookmark,level=0,closed=False)
        self.c.setFillColor(INK);self.c.setFont('CNBold',14);self.c.drawString(M,H-34,cn_text(title))
        self.c.setFont('CN',8.4);self.c.setFillColor(MUTED);self.c.drawString(M,H-51,cn_text(subtitle))
        self.c.setStrokeColor(INK);self.c.setLineWidth(.5);self.c.line(M,H-61,W-M,H-61)
    def footer(self):
        self.c.setFillColor(MUTED);self.c.setFont('CN',7)
        self.c.drawString(M,20,'SO(5) · 冻结数据的系统外推 v2 · 2026-10-21 · r 为残差描述量，s 为已测方案敏感性')
        self.c.drawRightString(W-M,20,str(self.page_no))
    def para(self,text,y,size=9.3,leading=14):
        p=Paragraph(cn_text(text),ParagraphStyle('p',fontName='CN',fontSize=size,leading=leading,textColor=INK,wordWrap='CJK'))
        _,h=p.wrap(W-2*M,y-40)
        assert y-h>=38,text
        p.drawOn(self.c,M,y-h)
        return y-h-9
    def cell(self,v,x,y,w,size=8.1,font='Body',align='center',color=INK):
        v=cn_text(v) if font.startswith('CN') else str(v)
        sw=pdfmetrics.stringWidth(v,font,size)
        if sw>w-4:size*= (w-4)/sw
        if size<6.3:self.overflows.append((self.page_no,v,size))
        self.c.setFont(font,size);self.c.setFillColor(color)
        if align=='left':self.c.drawString(x+2,y,v)
        else:self.c.drawCentredString(x+w/2,y,v)
    def header(self,cols,widths,y):
        self.c.setFillColor(LIGHT);self.c.rect(M,y-5,sum(widths),18,stroke=0,fill=1)
        x=M
        for col,w in zip(cols,widths):self.cell(col,x,y,w,size=8,font='CNBold');x+=w
    def finish(self):
        self.footer();self.c.save();assert not self.overflows,self.overflows

book=Book()

def notes():
    book.page('系统外推表：谱与 OPE','仅保留跨尺寸连续且通过判定门的结果；同一份表册中列有限 N、四种外推及误差。','method')
    y=H-81
    y=book.para('<b>结果范围。</b>谱采用原始能量本征态的 Δ，与论文 Table VI 的观测量相同，沿既有 Δstress≈3 的定标路径外推。仅纳入 N7–10 四个尺寸中，'
                '正反两个方向、以 1/N 和 1/√N 预测的四套匹配均一致，且替代全局匹配代价差均大于 0.05 的连续谱线。'
                f'共 {len(raw_records)} 条：稳定 P {sum(r["category"]=="P" for r in raw_records)} 条、单一家族稳定 D {sum(r["category"]=="D" for r in raw_records)} 条、'
                f'能量稳定但 P/D 或家族身份未定 {sum(r["category"]=="U" for r in raw_records)} 条。另有 57 条匹配方案不一致、36 条有替代匹配歧义、16 条连续尺寸不足，不强行给出同一算符的外推。',y)
    y=book.para('<b>类别门。</b>P 需各尺寸、各块拷贝均为 primary，同一 primary 轨迹，κ 阈值乘除 3 仍稳定，且 primary 权重保持 ≥0.9。'
                'D 需各尺寸、各拷贝均有 ≥0.9 的同一家族权重，父轨迹和级数一致；父 primary 的 κ 与跨 N 身份也需稳定。'
                '总 descendant 权重高但父家族不唯一的态归入 U，不伪造单一父算符。N5/N6 只在身份、判定和匹配歧义门同时通过时进入拟合。',y)
    y=book.para('<b>四种预先声明的形式。</b>M1: a+b/N；M2: a+b/N+c/N²；M3: a+b/√N；M4: a+b/√N+c/N。'
                'M1 延续冻结基线；M2 检查曲率；M3/M4 检查领先修正幂次的假设依赖，不声称这些幂次已由理论确定。'
                '所有模型均做无权最小二乘；每次必须保留至少 2 个残差自由度。参考值 a₀ 为分类有效后缀与 N6–10 交集上的 M1 截距。',y)
    y=book.para('<b>系统敏感性包络 s。</b>在允许的 N5–10、N6–10、N7–10 窗口上逐一拟合，并加入满足自由度门的所有单点删除拟合。'
                '对每个拟合 q，记截距 a_q、截距对各点的线性权重 h_qi、已观察到的有限 N 差异半径 ε_i。定义 '
                '<b>s = max_q [|a_q−a₀| + Σ_i |h_qi| ε_i]</b>。这同时覆盖所测模型、窗口、删点及观测到的拷贝/基底选择差异；不按结果是否接近论文来选择拟合。',y)
    y=book.para('<b>r 与误差读法。</b>M1 列是参考值 a₀，r 与 s 分列；可写为 a₀ ± r（残差描述）± s（方案敏感性）。'
                'r 是参考拟合的 OLS 截距 SE，只描述确定性有限尺寸残差；它不是随机测量误差。s 不是置信区间，也不是任意真实连续极限的严格界。'
                '只有四点时 M2/M4 以及删点检验不能满足自由度门，标 L。各模型列均列参考窗口上的截距，窗口与删点变化另外进入 s。',y)
    y=book.para('<b>差异来源。</b>谱的 ε 使用原始块拷贝 Δ 差异；P 另外加入该 raw Δ 与所有对应 KK-projected primary 模式 Δ 的最大差，'
                '作为已观察到的基底选择敏感性。D/U 不人为强制 Δ_D=Δ_P+n。C 表示恒等算符或定标 J/stress，数值不当作独立外推预测。'
                '† 表示所示早期有限 N 点未进入分类有效拟合；r 标记 SO(5) 表示未被 C₂ 唯一分辨。'
                'U 行的序列依次为 N7/N8/N9/N10：M 为混合，D? 为家族未定，? 为判定未认证。',y)
    book.para('<b>解释边界。</b>所有 a₀ 均为声明的有限尺寸模型下的 N→∞ 截距。该模型可能是 pseudo-critical，不能单凭这些截距确认真实 CFT 极限。'
              '未观测到的有限尺寸项、未纳入数据、态投影与生成元系统项不由上述包络自动覆盖。参考：Zhou et al., arXiv:2306.16435v3，Table VI、Sec. III C–F。',y,size=8.8,leading=13)

def spectrum_identity(r):
    rep=r['rep'].replace('35p','35′').replace('C2=15{84|154}','{84|154}').replace('C2=20{231|91}','{231|91}')
    first=f'{rep}, ℓ{r["L"]}{"+" if r["P"]>0 else "−"}'
    if r['category']=='P':second=name(r['primary_track'])
    elif r['category']=='D':second=f'{name(r["parent_track"])} + level {r["parent_level"]}'
    else:second=''.join(r['labels'][n]+'/' for n in [7,8,9,10]).rstrip('/')
    return first,second

WIDTHS=[35,154]+[42]*6+[43]*4+[40,45,43,42]
COLS=['ID','表示 / 身份']+[f'Δ{n}' for n in range(5,11)]+['M1 = a₀','M2','M3','M4','r','s','拟合 N','标记']
assert sum(WIDTHS)<W-2*M

def spectrum_table(category,title,key):
    data=[r for r in raw_records if r['category']==category]
    pages=math.ceil(len(data)/42)
    per=math.ceil(len(data)/pages)
    for part in range(pages):
        book.page(title,f'{len(data)} 条 · raw Δ · M1/M2/M3/M4 为参考窗口截距 · 第 {part+1}/{pages} 页',key if part==0 else None)
        book.header(COLS,WIDTHS,H-85)
        y=H-104
        for j,r in enumerate(data[part*per:(part+1)*per]):
            if j%2==0:book.c.setFillColor(HexColor('#f7f9fa'));book.c.rect(M,y-3,sum(WIDTHS),10.3,stroke=0,fill=1)
            identity,secondary=spectrum_identity(r)
            vals=[r['id'],identity+' : '+secondary]+[nfmt(r['values'].get(n))+('†' if n in r['values'] and n not in r['Ns_fit'] else '') for n in range(5,11)]
            vals += [nfmt(r['fit']['central'],4) if m=='M1' else nfmt(r['fit']['models'].get(m),4) for m in MODELS]
            vals += [valfmt(r['fit']['se_residual']),valfmt(r['fit']['systematic']),f'{min(r["Ns_fit"])}–10',r['flag_short'] or '—']
            x=M
            for col,(v,w) in enumerate(zip(vals,WIDTHS)):
                book.cell(v,x,y,w,size=8.2,font='Bold' if col==0 else 'Body')
                x+=w
            book.printed.append(r['id']);y-=10.4
        book.cell('L: only two-parameter models; †: displayed but excluded from fit; C: calibration; r: representation unresolved.  U labels refer to N7/N8/N9/N10.',M,47,W-2*M,size=7.8)

def ope_notes():
    book.page('OPE 系数：误差约定与四通道摘要','全表用 λiso；下面四个通道另换算为论文 f 约定。','ope_method')
    y=H-81
    y=book.para(f'<b>纳入规则。</b>仅保留有非零数值来源、N7–10 外线 primary 的各拷贝均在窗口内且 κ 稳定、跨 N 身份无歧义的曲线，共 {len(ope_records)} 条。'
                '已证明的代数零与纯数值残差不作非零系数外推。integer_KK（I）和 half_projected_local（H）保持独立；能量对应尚不足以证明两套投影向量严格等价。',y)
    y=book.para('<b>误差来源。</b>ε_i 是同一 namespace、同一 N、同一曲线不同块分量对冻结中位数的最大偏差；通过截距线性权重传播。'
                '同一有限 N 存在显著正负分量冲突的有符号曲线直接排除，不把符号错误当普通误差。当前有 3 条：T0035、T0085、T0086 的整数 T 插入对角通道。'
                '外推与误差公式、四模型及窗口/删点门同谱表。',y)
    y=book.para('<b>质量标记。</b>E = 所有参与拟合的外线满足精确能量匹配 |δΔ|&lt;10⁻⁶；~ = 至少一个为近似能量匹配 |δΔ|&lt;2×10⁻³。'
                '能量匹配不是向量一致性认证。近似曲线仍给出同样的模型/窗口外推，但未量化的向量投影偏差另存，不能把 r、s 当成完整误差。'
                's（小写标记）= 唯一不变量的有符号系数；其余为模长。! = 参考模长截距负，仅作诊断；0 = 敏感性区间含零。T 插入是 SO(5) 对称张量，不是 stress。',y)
    y=book.para('<b>论文使用范围。</b>本表给出可复查、可写入方法与结果部分的有限尺寸估计及敏感性，而不是为未测投影误差制造数值。'
                '高精度完整 OPE 误差仍需使用本次 primary 向量重新收缩。四通道换算因子分别为 1、1/√5、1/√2、1/(√5·2√2)。',y)
    y-=4
    widths=[80]+[63]*4+[100,90,95,110]
    cols=['通道','M1','M2','M3','M4','f∞','r（残差）','s₁/N','s（四模型）']
    book.header(cols,widths,y)
    for r in bench:
        y-=23;x=M
        vals=[r['channel']]+[nfmt(r['fit']['models'].get(m),5) for m in MODELS]+[nfmt(r['fit']['central'],5),valfmt(r['fit']['se_residual']),valfmt(r['fit']['systematic_1N']),valfmt(r['fit']['systematic'])]
        for v,w in zip(vals,widths):book.cell(v,x,y,w,size=10);x+=w
    y-=24
    y=book.para('s₁/N 仅含 M1/M2 的模型、窗口、删点和已观测分量差；s 另加入 M3/M4 的领先幂次假设敏感性。'
                '论文对所示 OPE 的算符污染给出 O(R⁻²)≈O(1/N)，但该项不排除哈密顿量修正或 walking 效应；因此保留两层敏感性，避免把备选幂次误称为已证明的修正律。',y,size=8.7,leading=13)
    book.para('命名：φ=5[0−,1]；S=1[0+,2]；T=14[0+,1]；J=10[1+,1]；stress=1[2+,1]。'
              '其余记为 rep[ℓP,b]，b 为冻结的同量子数 primary 序号。谱表 D 的父态采用此命名；能量稳定但家族不唯一者列 U。',y,size=9,leading=14)

OWIDTHS=WIDTHS
OCOLS=['ID','方案 / 插入 / X → Z']+[f'λ{n}' for n in range(5,11)]+['M1 = a₀','M2','M3','M4','r','s','拟合 N','质量']

def ope_table(match,title,key):
    data=sorted([r for r in ope_records if r['match']==match],key=lambda r:(r['namespace'],r['route'],r['X_track'],r['Z_track'],r['rank']))
    pages=math.ceil(len(data)/42)
    per=math.ceil(len(data)/pages)
    for part in range(pages):
        book.page(title,f'{len(data)} 条 · λiso · I=integer_KK，H=half_projected_local · 第 {part+1}/{pages} 页',key if part==0 else None)
        book.header(OCOLS,OWIDTHS,H-85)
        y=H-104
        for j,r in enumerate(data[part*per:(part+1)*per]):
            if j%2==0:book.c.setFillColor(HexColor('#f7f9fa'));book.c.rect(M,y-3,sum(OWIDTHS),10.3,stroke=0,fill=1)
            secondary=('I' if r['namespace']=='integer_KK' else 'H')+' / '+('φ' if r['route']=='phi' else r['route'])+f' / q={r["rank"]}'
            vals=[r['id'],secondary+': '+r['X_name']+' → '+r['Z_name']]+[valfmt(r['values'].get(n))+('†' if n in r['values'] and n not in r['Ns_fit'] else '') for n in range(5,11)]
            vals += [nfmt(r['fit']['models'].get(m),4) for m in MODELS]
            vals += [valfmt(r['fit']['se_residual']),valfmt(r['fit']['systematic']),f'{min(r["Ns_fit"])}–10',r['flags']]
            x=M
            for col,(v,w) in enumerate(zip(vals,OWIDTHS)):
                book.cell(v,x,y,w,size=8,font='Bold' if col==0 else 'Body',color=AMBER if '!' in r['flags'] else INK)
                x+=w
            book.printed.append(r['id']);y-=10.4
        book.cell('M1=a+b/N; M2=a+b/N+c/N²; M3=a+b/√N; M4=a+b/√N+c/N.  L: limited audit; †: not fitted; !: negative magnitude; 0: includes zero.',M,47,W-2*M,size=7.8)

notes()
spectrum_table('P','表 1｜连续且判定稳定的 primary','stable_P')
spectrum_table('D','表 2｜连续且单一家族稳定的 descendant','stable_D')
spectrum_table('U','表 3｜能量连续，但 P/D 或家族身份未定','stable_U')
ope_notes()
ope_table('E','表 4｜稳定外线、精确能量匹配的 OPE','ope_E')
ope_table('~','表 5｜稳定外线、近似能量匹配的 OPE（投影误差未量化）','ope_approx')
book.finish()
assert Counter(book.printed)==Counter([r['id'] for r in raw_records]+[r['id'] for r in ope_records])
pdf=PdfReader(PATH)
assert len(pdf.pages)==book.page_no
text='\n'.join(p.extract_text() for p in pdf.pages)
assert Counter(re.findall(r'\bS\d{4}\b',text))==Counter(r['id'] for r in raw_records)
assert Counter(re.findall(r'\bO\d{4}\b',text))==Counter(r['id'] for r in ope_records)
assert all(sha(SRC/n)==s for n,s in manifest['outputs'].items())
summary={'pdf':str(PATH),'pages':len(pdf.pages),'sha256':sha(PATH),'spectrum_categories':raw_audit['category_counts'],
         'OPE':ope_audit['by_match'],'cell_overflows':book.overflows,'source_unchanged':True,
         'all_rows_printed_exactly_once':True,'all_fits_residual_dof_ge_2':all(len(q['Ns'])-1-len(MODELS[q['model']])>=2 for r in raw_records+ope_records for q in r['fit']['fits'])}
(ROOT/'internal/summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
