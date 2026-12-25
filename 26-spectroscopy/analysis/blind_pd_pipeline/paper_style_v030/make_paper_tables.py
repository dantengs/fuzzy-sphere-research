"""Presentation-only paper tables from frozen blind-PD v0.3.0.

No state classifications or fits are recomputed. Three partial-window fits,
already present in primary_tracks.csv, supplement the 91-row T1 table.
"""
from pathlib import Path
from collections import Counter
import hashlib
import json
import math
import re

import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import black, HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parent
PIPE=ROOT.parent
SRC=PIPE/'results/blind_v0.3.0_20261021'
TABLES=PIPE/'results/blind_v0.3.0_20261021_tables'
OUT=ROOT/'output'
INTERNAL=ROOT/'internal'
OUT.mkdir(exist_ok=True);INTERNAL.mkdir(exist_ok=True)
PDF=OUT/'SO5_v030_N10_and_extrapolated_tables.pdf'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((SRC/'MANIFEST.json').read_text(encoding='utf-8'))
assert all(sha(SRC/f)==h for f,h in manifest['outputs'].items())
tab_hashes={f:sha(TABLES/f) for f in ['T1_primary_spectrum.csv','T2b_levels_N10.csv','T3_key_OPE.csv','U1_tableIII.csv']}
t1=pd.read_csv(TABLES/'T1_primary_spectrum.csv')
t2=pd.read_csv(TABLES/'T2b_levels_N10.csv')
t3=pd.read_csv(TABLES/'T3_key_OPE.csv')
u1=pd.read_csv(TABLES/'U1_tableIII.csv')
tracks=pd.read_csv(SRC/'primary_tracks.csv')
prim=pd.read_csv(SRC/'primaries_per_N.csv')
raw=pd.read_csv(SRC/'raw_levels_classified.csv')
curves=pd.read_csv(SRC/'ope_curves.csv')
integer=pd.read_csv(SRC/'ope_rows_integer_exact.csv')
stageb=pd.read_csv(SRC/'ope_rows_stageB_exact.csv')
assert len(t1)==91 and len(t2)==336 and len(t3)==79 and len(u1)==4
assert np.allclose(t1.err_with_model,np.hypot(t1.err_main,t1.model_diff),atol=1e-13)
assert np.allclose(t3.err_with_model,np.hypot(t3.err_main,t3.model_diff),atol=1e-13)
td=tracks.set_index('blind_name').to_dict('index')
ALIASES={'5|L0|P-1|b1':'φ','1|L0|P+1|b2':'S','14|L0|P+1|b1':'T',
         '10|L1|P+1|b1':'J','1|L2|P+1|b1':'stress','1|L0|P+1|b1':'1'}
FIXED={'1|L0|P+1|b1':0.,'10|L1|P+1|b1':2.,'1|L2|P+1|b1':3.}

def rep_label(s):
    return str(s).replace('35p','35′').replace('C2=15{84|154}','{84|154}').replace('C2=20{231|91}','{231|91}')

def finite(x):
    try:return bool(np.isfinite(float(x)))
    except (TypeError,ValueError):return False

def number(x,d=3):
    if not finite(x):return '—'
    x=float(x)
    if abs(x)<0.5*10**(-d):x=0.
    return f'{x:.{d}f}'

def error_number(x):
    if not finite(x):return '—'
    x=float(x)
    if x==0:return '0'
    if abs(x)<0.001:return f'{x:.1e}'
    return f'{x:.2g}'

def estimate(v,e):
    if not finite(v):return '—'
    if not finite(e):return number(v,3)
    v=float(v);e=abs(float(e))
    if e<1e-10:return number(v,3)
    d=max(0,min(5,1-math.floor(math.log10(e))))
    return f'{v:.{d}f}({round(e*10**d)})'

primary=[]
for p in prim[prim.N.eq(10)&prim.in_window].to_dict('records'):
    existing=t1[t1.blind_name.eq(p['blind_name'])]
    tr=td[p['blind_name']]
    if len(existing):
        d=existing.iloc[0].to_dict();origin='T1'
    else:
        assert tr['fit_fit_status']=='partial_main_window'
        d=dict(blind_name=p['blind_name'],rep=p['rep'],L=p['L'],P=p['P'],Ns=tr['Ns'],
               Delta_N10=p['Delta'],Delta_inf=tr['fit_intercept'],err_main=tr['fit_err_main'],
               model_diff=tr['fit_model_diff'],err_with_model=tr['fit_err_with_model'],
               model_dominated=tr['fit_model_dominated'],all_kappa_stable=tr['all_kappa_stable'],
               any_ambiguous=tr['any_ambiguous'],fit_status=tr['fit_fit_status'])
        origin='primary_tracks (existing partial fit)'
    assert abs(d['Delta_N10']-p['Delta'])<1e-10
    d.update(C2=int(p['C2']),origin=origin,fit_Ns=tr['fit_fit_Ns'])
    d['flags']=('p' if d['fit_status']!='ok' else '')+('k' if not d['all_kappa_stable'] else '')+('a' if d['any_ambiguous'] else '')+('m' if d['model_dominated'] else '')
    if d['blind_name'] in FIXED:d['flags']='C'
    if str(d['rep']).startswith('C2='):d['flags']+='r'
    primary.append(d)
primary.sort(key=lambda r:(r['C2'],r['Delta_N10'],r['L'],r['P']))
for i,r in enumerate(primary,1):r['id']=f'P{i:02d}'
pdct={r['blind_name']:r for r in primary}
assert len(primary)==94 and len(pdct)==94

def op(s):return ALIASES.get(s,pdct[s]['id'])

def raw_key(r):
    return (str(r['rep']),int(r['L']),int(r['P']),round(float(r['Delta']),8))
raw10={raw_key(r):r for r in raw[raw.N.eq(10)].to_dict('records')}
classes={'primary':'P','descendant':'D','mixed_primary_descendant':'M',
         'nonprimary_no_family_coverage':'N0','nonprimary_partial_family_coverage':'Np'}
levels=[]
for r in t2.to_dict('records'):
    original=raw10[raw_key(r)]
    r.update(C2=int(original['C2']),key=original['phys_level_key'],parent_weight=original['parent_weight'])
    r['kind']=classes.get(r['cls'],'?')
    r['family']='';r['level']='';r['group']=''
    if r['cls']=='primary':
        fam=pdct[r['primary_blind_name']]
        r['family']=fam['id'];r['level']='0';r['group']=fam['id'];r['group_Delta']=fam['Delta_N10']
    elif r['cls']=='descendant':
        fam=pdct[r['parent_blind_name']]
        r['family']=fam['id']+('*' if float(r['parent_weight'])<.9 else '')
        r['level']=str(int(r['parent_level']));r['group']=fam['id'];r['group_Delta']=fam['Delta_N10']
    else:r['group']=r['kind'];r['group_Delta']=100.+{'M':0,'N0':1,'Np':2}.get(r['kind'],3)
    r['flags']=('b' if r['gate_band'] else '')+('c' if not r['copy_class_consistent'] else '')+('r' if str(r['rep']).startswith('C2=') else '')
    levels.append(r)
levels.sort(key=lambda r:(r['C2'],r['group_Delta'],r['group'],int(r['level'] or 0),r['Delta'],r['L']))
assert len(levels)==336

# Reproduce only the frozen component selection for contraction-quality labels.
# This reads already contracted values; no vectors or matrix elements are edited.
ext=stageb[stageb.namespace.eq('11ext_exact_blind_vectors')].copy()
ext['sector']='s1_s1_ext'
int_all=pd.concat([integer,ext],ignore_index=True)
ope=[]
for r in t3.to_dict('records'):
    cs=curves[curves.source.eq(r['source'])&curves.route.eq(r['route'])&curves['rank'].eq(r['rank'])&
              curves.X_blind_name.eq(r['X_blind_name'])&curves.Z_blind_name.eq(r['Z_blind_name'])]
    assert len(cs)==1
    c=cs.iloc[0].to_dict()
    assert abs(c['lambda_iso_N10']-r['lambda_iso_N10'])<1e-10
    assert abs(c['iso_intercept']-r['lambda_iso_inf'])<1e-10
    data=int_all if r['source'].startswith('integer') else stageb[stageb.namespace.eq('half_exact_blind_vectors')]
    g=data[data.route.eq(r['route'])&data['rank'].eq(r['rank'])&data.X_blind_name.eq(r['X_blind_name'])&
           data.Z_blind_name.eq(r['Z_blind_name'])&data.publishable&np.isfinite(data.lambda_blind)].copy()
    selected=[]
    for n,h in g.groupby('N'):
        h=h.assign(_p=h.sector.map(lambda x:0 if x=='s0_s0' else 2 if x=='s1_s1_ext' else 1)).sort_values('_p')
        first=h.iloc[0]
        expected=c[f'lambda_iso_N{int(n)}']
        got=float(first.lambda_blind)
        if r['phase_convention'].startswith('magnitude'):got=abs(got)
        assert abs(got-expected)<1e-8*max(1,abs(expected))
        residual=float(first.target_span_residual) if finite(first.target_span_residual) else 0.
        selected.append(dict(N=int(n),residual=residual,sector=str(first.sector)))
    r10=[x for x in selected if x['N']==10]
    assert len(r10)==1
    res_all=max(x['residual'] for x in selected)
    quality=('I' if r['source'].startswith('integer') else 'H')+':'+('E' if r10[0]['residual']<=1e-8 else 'p')+'/'+('E' if res_all<=1e-8 else 'p')
    if r['phase_convention'].startswith('signed'):quality+='s'
    if r['model_diff']>r['err_main']:quality+='m'
    if r['X_blind_name']=='1|L0|P+1|b1' or r['Z_blind_name']=='1|L0|P+1|b1':quality+='C'
    r.update(quality=quality,residual_N10=r10[0]['residual'],residual_all=res_all,
             fit_Ns=c['iso_fit_Ns'],selected_sources=selected,
             channel=op(r['X_blind_name'])+' '+('φ' if r['route']=='phi' else r['route'])+'→'+op(r['Z_blind_name']))
    ope.append(r)
ope.sort(key=lambda r:({'5|L0|P-1|b1':0,'14|L0|P+1|b1':1,'1|L0|P+1|b2':2}[r['X_blind_name']],
                      {'phi':0,'S':1,'T':2}[r['route']],r['Z_Delta_N10'],r['source']))

bench=[]
for r in u1.to_dict('records'):
    match=[c for c in curves.to_dict('records') if c['source']==r['source'] and c['route']=='phi' and
           c['X_blind_name']=='5|L0|P-1|b1' and c['Z_blind_name']==r['Z']]
    assert len(match)==1
    c=match[0];factor=r['convention_factor']
    r.update(f10=c['lambda_iso_N10']*factor,err_total=math.hypot(r['ours_err_main'],r['ours_model_diff']),
             source_code='I' if r['source'].startswith('integer') else 'H',
             short_channel=r['channel'].replace('phi x phi -> ','φφ→'))
    assert abs(c['iso_intercept']*factor-r['ours_paper_convention'])<1e-12
    bench.append(r)

for f,file in [('Body','times.ttf'),('Bold','timesbd.ttf')]:
    pdfmetrics.registerFont(TTFont(f,'C:/Windows/Fonts/'+file))
pdfmetrics.registerFont(TTFont('CN','C:/Windows/Fonts/msyh.ttc'))
pdfmetrics.registerFont(TTFont('CNBold','C:/Windows/Fonts/msyhbd.ttc'))
pdfmetrics.registerFontFamily('CN',normal='CN',bold='CNBold',italic='CN',boldItalic='CNBold')
W,H=A4;M=27;INK=HexColor('#182d3c');MUTED=HexColor('#4b5963');LIGHT=HexColor('#edf2f5')

def cn(s):
    return str(s).replace('₀','0').replace('₁','1').replace('₂','2').replace('10⁻⁸','10^(-8)')

class Book:
    def __init__(self):
        self.c=canvas.Canvas(str(PDF),pagesize=A4,invariant=1)
        self.c.setTitle('SO(5) v0.3.0: N=10 spectrum and N≤10 extrapolations')
        self.c.setAuthor('blind_pd_pipeline v0.3.0; presentation-only tables')
        self.page_num=0;self.started=False;self.overflows=[]
        self.printed_primary=[];self.printed_levels=[];self.printed_ope=[]
    def page(self,title,subtitle,key):
        if self.started:self.footer();self.c.showPage()
        self.started=True;self.page_num+=1
        self.c.bookmarkPage(key);self.c.addOutlineEntry(title,key,level=0,closed=False)
        self.c.setFont('CNBold',13);self.c.setFillColor(INK);self.c.drawString(M,H-34,cn(title))
        self.c.setFont('CN',8);self.c.setFillColor(MUTED);self.c.drawString(M,H-51,cn(subtitle))
        self.c.setStrokeColor(INK);self.c.setLineWidth(.6);self.c.line(M,H-60,W-M,H-60)
    def footer(self):
        self.c.setFont('CN',7);self.c.setFillColor(MUTED)
        self.c.drawString(M,22,'v0.3.0 · 2026-10-21 · 仅排版既有结果，不更改判定或重做拟合')
        self.c.drawRightString(W-M,22,str(self.page_num))
    def text(self,s,x,y,w,size=8,font='Body',align='center',bold=False):
        s=cn(s) if font.startswith('CN') else str(s)
        if w<=12 and s=='—':s='-'
        if bold:font='Bold' if font=='Body' else 'CNBold'
        width=pdfmetrics.stringWidth(s,font,size)
        if width>w-4:size*= (w-4)/width
        if size<6.5:self.overflows.append([self.page_num,s,size])
        self.c.setFont(font,size);self.c.setFillColor(INK)
        if align=='left':self.c.drawString(x+2,y,s)
        else:self.c.drawCentredString(x+w/2,y,s)
    def paragraph(self,s,y,size=8,leading=12):
        p=Paragraph(cn(s),ParagraphStyle('n',fontName='CN',fontSize=size,leading=leading,wordWrap='CJK',textColor=INK))
        _,h=p.wrap(W-2*M,y-36)
        assert y-h>=40,(self.page_num,s)
        p.drawOn(self.c,M,y-h)
        return y-h-7
    def header(self,cols,widths,x,y):
        self.c.setFillColor(LIGHT);self.c.rect(x,y-5,sum(widths),17,stroke=0,fill=1)
        for col,w in zip(cols,widths):self.text(col,x,y,w,size=7.5,font='CNBold');x+=w
    def line(self,x,y,w,solid=False):
        self.c.setStrokeColor(INK if solid else HexColor('#a1abb3'));self.c.setLineWidth(.5 if solid else .3)
        self.c.setDash([] if solid else [2,2]);self.c.line(x,y,x+w,y);self.c.setDash([])
    def finish(self):
        self.footer();self.c.save();assert not self.overflows,self.overflows

b=Book()

def primary_page():
    b.page('表 1｜Primary 谱：N=10 与 N≤10 外推','Δ≤6.25，ℓ≤4；94 个 N10 模式：91 个主窗口拟合 + 3 个既有 N7–10 拟合。','primaries')
    y=b.paragraph('列出 projected primary 模式，而非原始能量本征态。P01–P94 为本表编号，供后裔与 OPE 表引用；同表示、同自旋与宇称的不同模式分列。',H-76,8,12)
    widths=[22,12,12,48,41,66,39,25]
    cols=['编号','ℓ','P','rep.','Δ10','Δ∞(εtot)','δmodel','标记']
    gap=W-2*M-2*sum(widths)
    for panel in range(2):
        x0=M+panel*(sum(widths)+gap);b.header(cols,widths,x0,y-13)
        yy=y-31;prev=None
        for r in primary[panel*47:(panel+1)*47]:
            if prev is not None and prev!=r['C2']:b.line(x0,yy+7.5,sum(widths),True)
            prev=r['C2']
            est=estimate(r['Delta_inf'],r['err_with_model'])
            if r['blind_name'] in FIXED:est=f'{FIXED[r["blind_name"]]:g} [C]'
            vals=[r['id'],r['L'],'+' if r['P']>0 else '−',rep_label(r['rep']),number(r['Delta_N10']),est,
                  '—' if r['blind_name'] in FIXED else error_number(r['model_diff']),r['flags'] or '—']
            x=x0
            for v,w in zip(vals,widths):b.text(v,x,yy,w,size=8);x+=w
            b.printed_primary.append(r['id']);yy-=10.5
    notes_y=yy-20
    notes_y=b.paragraph('<b>外推与误差。</b>中心值为既有 a+b/N 拟合的截距，主窗口 N6–10；p 为 N7–10 的部分主窗口拟合。'
                        'εmain = √(SE²+换窗最大差²)，参考窗为 N5–9、N7–10；δmodel 为同一主窗口二次拟合与线性拟合的截距差。'
                        '本表括号给 εtot = √(εmain²+δmodel²)，末位数字记法如 1.44(12)。这描述已测拟合敏感性，不是严格置信区间。',notes_y,8,12)
    notes_y=b.paragraph('<b>标记。</b>m：δmodel>εmain；k：κ 阈值乘除 3 后并非所有尺寸稳定；a：跨 N 对应有歧义；C：恒等算符或 J/stress 定标条件，不能当独立外推验证；'
                        'r：C2 未唯一分辨表示。{84|154}、{231|91} 保留源文件的表示歧义。有限 N 的模式混合展宽不等同于表内拟合误差。',notes_y,8,12)
    aliases='；'.join(f'{alias}={pdct[key]["id"]}' for key,alias in ALIASES.items())
    b.paragraph('<b>常用算符。</b>'+aliases+'。其余编号的量子数见本表。',notes_y,8,12)

def levels_pages():
    widths=[12,12,38,35,20,35,10,11]
    cols=['ℓ','P','rep.','Δ10','类','家族','n','标']
    gap=(W-2*M-3*sum(widths))/2
    for part in range(2):
        subset=levels[part*168:(part+1)*168]
        b.page(f'表 2｜N=10 完整低能谱（{part+1}/2）','按 SO(5) 表示及既有家族分组；实线分表示，短虚线分家族，仿论文 Table VI。',f'levels_{part}')
        y=b.paragraph('Δ≤6.25，ℓ≤4；共 336 个能级（P 64、D 173、M 66、N0 15、Np 18）。这里的 Δ10 是原始能级；表 1 的 Δ10 是投影模式，二者不可逐行混同。',H-76,8,12)
        for panel in range(3):
            x0=M+panel*(sum(widths)+gap);b.header(cols,widths,x0,y-13)
            yy=y-31;previous=None
            for r in subset[panel*56:(panel+1)*56]:
                group=(r['C2'],r['group'])
                if previous is not None and group!=previous:b.line(x0,yy+7.1,sum(widths),solid=previous[0]!=group[0])
                previous=group
                vals=[r['L'],'+' if r['P']>0 else '−',rep_label(r['rep']),number(r['Delta']),r['kind'],r['family'] or '—',r['level'] or '—',r['flags'] or '—']
                x=x0
                for i,(v,w) in enumerate(zip(vals,widths)):
                    b.text(v,x,yy,w,size=7.6,bold=r['kind']=='P');x+=w
                b.printed_levels.append(r['key']);yy-=9.8
        note_y=yy-20
        note_y=b.paragraph('<b>类别。</b>P：primary；D：总 descendant 子空间权重≥0.9；M：primary/descendant 混合；N0/Np：已判非 primary，但现有家族无覆盖/部分覆盖。'
                            '后两者不强行等同于已定位父算符的 D。b：门槛带；c：块拷贝分类不同；r：表示未唯一分辨。',note_y,7.7,11)
        b.paragraph('<b>家族列。</b>Pxx 引用表 1，n 为作用升算符的级数。* 表示存储的最大单一家族权重低于 0.9，故只保留候选父项，不声称唯一父家族。'
                    '本版已处理的 Δ∞ 属于 primary 模式；D/M/N0/Np 在本表列 N10 结果，独立 Δ∞ 尚无正式输出。后裔级数 n 用于标识，不作为独立外推的替代。',note_y,7.7,11)

def ope_page():
    b.page('表 3｜关键 OPE：N=10 与 N≤10 外推','X∈{φ,T,S}；79 条已处理曲线。λiso 为内部约定，论文 f 约定单列于下方。','ope')
    y=b.paragraph('通道记作“X 插入→Z”，Pxx 引用表 1。I/H 为整数/半整数路线；质量按“N10 / 全尺寸”记为 E 或 p：E 为完整收缩，p 为生产模式空间的部分展开。s 为带符号对角系数，其余取模长。',H-76,7.8,11)
    widths=[61,40,65,32,32,35]
    cols=['X O→Z','λ10','λ∞(εtot)','δmodel','δcopy','质量']
    gap=W-2*M-2*sum(widths)
    counts=[40,39]
    for panel in range(2):
        x0=M+panel*(sum(widths)+gap);b.header(cols,widths,x0,y-13)
        yy=y-31
        rows_panel=ope[:40] if panel==0 else ope[40:]
        for j,r in enumerate(rows_panel):
            if j%2==0:b.c.setFillColor(HexColor('#f7f9fa'));b.c.rect(x0,yy-3,sum(widths),10.2,stroke=0,fill=1)
            vals=[r['channel'],number(r['lambda_iso_N10'],4),estimate(r['lambda_iso_inf'],r['err_with_model']),
                  error_number(r['model_diff']),error_number(r['cross_sector_abs_spread']),r['quality']]
            x=x0
            for v,w in zip(vals,widths):b.text(v,x,yy,w,size=7.8);x+=w
            b.printed_ope.append((r['source'],r['route'],r['rank'],r['X_blind_name'],r['Z_blind_name']))
            yy-=10.4
    yy=min(y-31-40*10.4,yy)-13
    b.c.setFont('CNBold',9);b.c.setFillColor(INK);b.c.drawString(M,yy,'表 4｜四个 φφ 系数：换算至论文 Table III 约定')
    yy-=21
    widths=[65,80,125,90,90,82]
    cols=['通道','f10','f∞(εtot)','εmain','δmodel','路线']
    b.header(cols,widths,M,yy)
    for r in bench:
        yy-=16;x=M
        vals=[r['short_channel'],number(r['f10'],4),estimate(r['ours_paper_convention'],r['err_total']),
              error_number(r['ours_err_main']),error_number(r['ours_model_diff']),r['source_code']]
        for v,w in zip(vals,widths):b.text(v,x,yy,w,size=8.5);x+=w
    yy-=18
    yy=b.paragraph('<b>误差。</b>沿用表 1 的 εtot；m 表示 δmodel>εmain。δcopy 是源表中观察到的跨块 |λ| 最大差，单独列为诊断，不已计入 εtot；0 不代表做过独立跨块验证。'
                    'E 的生产空间剩余权重≤10^(-8)；p 曲线仍有未量化的空间截断偏差，括号误差不是完整误差界。C 为真空归一通道。I 与 H 独立列出。',yy,7.5,10.5)
    yy=b.paragraph('<b>缺项。</b>35′–φ–35′ 及部分 35′–T–35′ 分量因 s1_s1 的 CG 为零仍缺；需开发 s0_s2 的插入边，未填 0。'
                    '四个 φφ 通道的换算因子依次为 1、1/√5、1/√2、1/(√5·2√2)，T 表示 SO(5) 张量，stress 为应力张量。',yy,7.5,10.5)
    b.paragraph('<b>来源。</b>blind_pd_pipeline v0.3.0，T1/T2b/T3/U1 及正式冻结 CSV。样式参考 arXiv:2306.16435v3 的 Table VI。'
                '所有外推均为既有有限尺寸拟合，不构成真实连续 CFT 极限的认证。',yy,7.3,10)

primary_page();levels_pages();ope_page();b.finish()
assert b.page_num==4
assert Counter(b.printed_primary)==Counter(r['id'] for r in primary)
assert Counter(b.printed_levels)==Counter(r['key'] for r in levels)
assert Counter(b.printed_ope)==Counter((r['source'],r['route'],r['rank'],r['X_blind_name'],r['Z_blind_name']) for r in ope)
assert all(sha(SRC/f)==h for f,h in manifest['outputs'].items())
assert all(sha(TABLES/f)==h for f,h in tab_hashes.items())
reader=PdfReader(PDF)
assert len(reader.pages)==4
assert all(len(p.extract_text())>500 for p in reader.pages)
audit=dict(source_version='0.3.0',source_manifest_sha256=sha(SRC/'MANIFEST.json'),table_sha256=tab_hashes,
           primary_modes=94,primary_main_fits=91,primary_existing_partial_fits=3,N10_levels=336,key_OPE=79,
           half_key_curves_partial_over_sizes=sum(r['source'].startswith('half') and r['residual_all']>1e-8 for r in ope),
           single_family_weak_N10=sum(r['cls']=='descendant' and r['parent_weight']<.9 for r in levels),
           pages=4,overflows=b.overflows,source_unchanged=True,pdf_sha256=sha(PDF),
           supplementary_primary_names=[r['blind_name'] for r in primary if r['origin']!='T1'],
           OPE_quality=[dict(channel=r['channel'],source=r['source'],quality=r['quality'],residual_N10=r['residual_N10'],residual_all=r['residual_all']) for r in ope])
(INTERNAL/'audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in audit.items() if k not in ['OPE_quality','table_sha256']},ensure_ascii=False,indent=2))
