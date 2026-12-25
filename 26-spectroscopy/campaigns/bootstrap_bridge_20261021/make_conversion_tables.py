"""Verified FS(v0.3.0)->actual AutoEqu O5 VST bridge and numerical comparison.

Consumes frozen fits; no normalization is tuned to bootstrap data and no fit is
recomputed. Source-error boxes are propagated conservatively through ratios.
"""
from pathlib import Path
import hashlib
import json
import math
from collections import Counter
from fractions import Fraction

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
INT=ROOT/'internal';OUT=ROOT/'output'
OUT.mkdir(exist_ok=True)
FS=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.0_20261021')
KEY=FS.parent/'blind_v0.3.0_20261021_tables/T3_key_OPE.csv'
BOOT=json.loads((INT/'bootstrap_source_extract.json').read_text(encoding='utf-8'))
GCHECK=json.loads((INT/'group_normalization_checks.json').read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((FS/'MANIFEST.json').read_text(encoding='utf-8'))
assert all(sha(FS/n)==h for n,h in manifest['outputs'].items())
assert GCHECK['actual_numeric_vs_exact_generic_coefficient_max_abs_error']<1e-100
curves=pd.read_csv(FS/'ope_curves.csv')
ikey=pd.read_csv(KEY)
ledger=pd.read_csv(FS/'normalization_constants.csv')
rawI=pd.read_csv(FS/'ope_rows_integer_exact.csv')
rawB=pd.read_csv(FS/'ope_rows_stageB_exact.csv')
norm10=ledger[ledger.N.eq(10)].set_index('quantity').value.to_dict()
PH='5|L0|P-1|b1';S='1|L0|P+1|b2';T='14|L0|P+1|b1'
J='10|L1|P+1|b1';TAU='1|L2|P+1|b1'
ALIASES={PH:'φ',S:'S',T:'T',J:'J',TAU:'τ','1|L0|P+1|b1':'1'}
INSERT_DIM={'phi':5,'S':1,'T':14}
R14=14**.25

def dim(blind_name):
    rep=blind_name.split('|')[0]
    if rep=='35p':return 35
    return int(rep)

def short(blind_name):
    if blind_name in ALIASES:return ALIASES[blind_name]
    rep,L,P,b=blind_name.split('|')
    return f'{rep.replace("35p","35′")}[{L[1:]}{"+" if P=="P+1" else "−"},{b[1:]}]'

def odd_double_factorial(n):return math.prod(range(1,n+1,2))
def kappa(l):return Fraction(math.factorial(l),odd_double_factorial(2*l-1))
def group(a,b,r):return (r/(a*b))**.25
def spin(l):return math.sqrt(float(kappa(l)))
def curve(route,x,z,source='integer_exact_blind_vectors',rank=0):
    q=curves[curves.source.eq(source)&curves.route.eq(route)&curves['rank'].eq(rank)&curves.X_blind_name.eq(x)&curves.Z_blind_name.eq(z)]
    assert len(q)==1,(route,x,z,source,rank)
    return q.iloc[0].to_dict()
def summary(c,factor):
    return dict(ten=float(c['lambda_iso_N10'])*factor,inf=float(c['iso_intercept'])*factor,
                error=float(c['iso_err_with_model'])*abs(factor),error_main=float(c['iso_err_main'])*abs(factor),
                model_diff=float(c['iso_model_diff'])*abs(factor))

# Preferred route: all five are signed diagonal matrix elements in zonal s0s0.
# A single S-field phase is fixed from Z_S_raw=-1, never by pointwise abs().
specs=[('svv','φ S φ','S',PH,PH,-1.,'−1'),('vvt','φ T φ','T',PH,PH,1/R14,'14^(-1/4)'),
       ('sss','S S S','S',S,S,-1.,'−1'),('stt','T S T','S',T,T,-1.,'−1'),
       ('ttt','T T T','T',T,T,1/R14,'14^(-1/4)')]
lead={}
for label,path,route,x,z,factor,exact in specs:
    c=curve(route,x,z)
    assert c['phase_convention']=='signed_diagonal_same_state'
    lead[label]=dict(label=label,path=path,route=route,x=x,z=z,factor=factor,exact=exact,source=c,**summary(c,factor))
assert norm10['Z_S_raw']==-1
assert curves.loc[curves.source.eq('integer_exact_blind_vectors')&curves.route.eq('S')&curves.X_blind_name.eq(S)&curves.Z_blind_name.eq(S),'lambda_iso_N5'].iloc[0]>0
assert -lead['sss']['source']['lambda_iso_N5']<0 and lead['sss']['ten']>0

br={k:float(v) for k,v in zip(BOOT['Vtheta_basis'],BOOT['Vtheta_relative_vector'])}
ba={k:float(v) for k,v in BOOT['leading_absolute_beta_from_Vtheta_factor'].items()}
den=lead['vvt']
ratios=[]
for key in ['svv','sss','stt','ttt']:
    a=lead[key]
    assert den['inf']>den['error']>0
    corners=[(a['inf']+sa*a['error'])/(den['inf']+sd*den['error']) for sa in [-1,1] for sd in [-1,1]]
    ratios.append(dict(label=key,ten=a['ten']/den['ten'],inf=a['inf']/den['inf'],
                       lower=min(corners),upper=max(corners),bootstrap=br[key],
                       relative_percent=100*(a['inf']/den['inf']/br[key]-1)))

# Alternative permutations/local insertions are retained as independent finite-N
# estimators; they are not forced equal or averaged.
alternatives=[]
for key,route,x,z in [('svv','phi',PH,S),('vvt','phi',PH,T),('stt','T',S,T)]:
    c=curve(route,x,z)
    fac=group(dim(x),INSERT_DIM[route],dim(z))
    alternatives.append(dict(label=key,path=short(x)+' '+('φ' if route=='phi' else route)+'→'+short(z),
                             factor=fac,**summary(c,fac)))

GROUPS=[('φφ','1',5,5,1,'1/√5','even'),('φφ','10',5,5,10,'(2/5)^(1/4)','odd'),
        ('φφ','14',5,5,14,'14^(1/4)/√5','even'),('φS','5',5,1,5,'1','all'),
        ('φT','5',5,14,5,'14^(-1/4)','all'),('φT','30',5,14,30,'(3/7)^(1/4)','all'),
        ('φT','35',5,14,35,'2^(-1/4)','all'),('SS','1',1,1,1,'1','even'),
        ('ST','14',1,14,14,'1','all'),('TT','1',14,14,1,'1/√14','even'),
        ('TT','10',14,14,10,'(5/98)^(1/4)','odd'),('TT','14',14,14,14,'14^(-1/4)','even'),
        ('TT','35′',14,14,35,'(5/28)^(1/4)','even'),('TT','55',14,14,55,'(55/196)^(1/4)','even'),
        ('TT','81',14,14,81,'3/√14','odd')]
conversion=[dict(pair=a,rep=r,dX=x,dY=y,dR=z,exact=e,group=group(x,y,z),spin_selection=p) for a,r,x,y,z,e,p in GROUPS]
spin_table=[]
for l in range(5):
    c_squared=Fraction(odd_double_factorial(2*l+1),math.factorial(l))
    assert kappa(l)*c_squared==2*l+1
    spin_table.append(dict(l=l,kappa=str(kappa(l)),factor=spin(l),raw_combined=math.sqrt(2*l+1)))

# Exact invariant/permutation and independent free-scalar boundary checks.
for a,b,r in [(5,5,1),(5,5,14),(14,14,1),(14,14,14),(5,14,35)]:
    assert Fraction(r,a*b)/r**2==Fraction(a,r*b)/a**2==Fraction(1,a*b*r)
assert abs(group(5,5,1)*math.sqrt(5)-1)<1e-15
assert Fraction(3,8)*kappa(2)==Fraction(1,4)

# Raw N10 contraction multipliers, including the frozen Z and CG exactly once.
raw_specs=[('φφ→S','phi',PH,S,0,'I'),('φφ→T','phi',PH,T,0,'I'),
           ('φ S→φ','S',PH,PH,0,'I'),('φ T→φ','T',PH,PH,0,'I'),
           ('SS→S','S',S,S,0,'I'),('T S→T','S',T,T,0,'I'),('TT→T','T',T,T,0,'I'),
           ('φφ→J','phi',PH,J,1,'H'),('φφ→τ','phi',PH,TAU,2,'I')]
raw_table=[]
for label,route,x,z,l,ns in raw_specs:
    frame=rawI if ns=='I' else rawB[rawB.namespace.eq('half_exact_blind_vectors')]
    g=frame[frame.N.eq(10)&frame.route.eq(route)&frame['rank'].eq(l)&frame.X_blind_name.eq(x)&frame.Z_blind_name.eq(z)&frame.publishable]
    if ns=='I':g=g[g.sector.eq('s0_s0')]
    assert len(g)==1,(label,len(g))
    rr=g.iloc[0]
    fac=group(dim(x),INSERT_DIM[route],dim(z))*spin(l)
    multiplier=math.sqrt(2*l+1)*group(dim(x),INSERT_DIM[route],dim(z))/(rr.normalization_Z_abs*abs(rr.cg_iso))
    assert abs(multiplier*abs(rr.me)-fac*abs(rr.lambda_blind))<1e-9
    raw_table.append(dict(channel=label,sector=rr.sector,l=l,Z=float(rr.normalization_Z_abs),CG_abs=abs(float(rr.cg_iso)),
                          FS_to_beta=fac,raw_abs_multiplier=multiplier))

# Boundary EFM roots are retained only as explicitly conditional diagnostics.
res=BOOT['selected_raw_residues']
boundary=[]
for label,route,x,z,l,source,key,idx in [
    ('φφ→J','phi',PH,J,1,'half_exact_blind_vectors','current',0),
    ('φφ→τ','phi',PH,TAU,2,'integer_exact_blind_vectors','stress',0),
    ('SS→τ','S',S,TAU,2,'integer_exact_blind_vectors','stress',1),
    ('TT→τ','T',T,TAU,2,'integer_exact_blind_vectors','stress',2)]:
    c=curve(route,x,z,source,l)
    fac=group(dim(x),INSERT_DIM[route],dim(z))*spin(l)
    # The extract's dictionary key is discovered from its semantic label below.
    choices=[v for v in res if v['representation']==('S' if key=='stress' else 'A') and v['spin']==l]
    assert len(choices)==1,(key,res)
    rv=choices[0]
    vec=rv['ope_components']
    if isinstance(vec,str):vec=vec.split(';')
    assert vec is not None,rv
    bv=abs(float(vec[idx]))
    boundary.append(dict(channel=label,factor=fac,bootstrap=bv,source=source,**summary(c,fac)))

# Convert every already processed key curve, preserving namespace, phase and
# partial-span quality labels from the previous presentation audit where valid.
prior=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/paper_style_v030/internal/audit.json')
prior_audit=json.loads(prior.read_text(encoding='utf-8'))
assert prior_audit['table_sha256']['T3_key_OPE.csv']==sha(KEY)
qdict={(q['source'],q['channel']):q for q in prior_audit['OPE_quality']}
all79=[]
# Reconstruct the existing paper-style Pxx identifier dictionary deterministically.
p10=pd.read_csv(FS/'primaries_per_N.csv');p10=p10[p10.N.eq(10)&p10.in_window].sort_values(['C2','Delta','L','P'])
pid={r.blind_name:f'P{i:02d}' for i,r in enumerate(p10.itertuples(),1)}
def old_op(name):return 'stress' if name==TAU else ALIASES.get(name,pid[name])
for r in ikey.to_dict('records'):
    gfac=group(dim(r['X_blind_name']),INSERT_DIM[r['route']],dim(r['Z_blind_name']))
    fac=gfac*spin(int(r['rank']))
    signed=r['phase_convention'].startswith('signed')
    if signed and r['route']=='S':fac=-fac
    channel=old_op(r['X_blind_name'])+' '+('φ' if r['route']=='phi' else r['route'])+'→'+old_op(r['Z_blind_name'])
    q=qdict[(r['source'],channel)]
    all79.append(dict(channel=short(r['X_blind_name'])+' '+('φ' if r['route']=='phi' else r['route'])+'→'+short(r['Z_blind_name']),
                      factor=fac,ten=r['lambda_iso_N10']*fac,inf=r['lambda_iso_inf']*fac,
                      error=r['err_with_model']*abs(fac),quality=q['quality'],source=r['source'],
                      phase_convention=r['phase_convention'],signed=signed))
    if r['Z_blind_name']=='1|L0|P+1|b1':
        assert abs(all79[-1]['ten']-1)<1e-9 and abs(all79[-1]['inf']-1)<1e-9
assert len(all79)==79
all79.sort(key=lambda r:(r['channel'],r['source']))

analysis=dict(group_table=conversion,spin_table=spin_table,leading=lead,ratios=ratios,alternatives=alternatives,
              raw_N10=raw_table,boundary=boundary,converted_key79=all79,normalization_N10=norm10,
              bootstrap_dataset=BOOT['dataset'],bootstrap_point=BOOT['coordinates_exact_stored_strings'],
              FS_manifest_sha256=sha(FS/'MANIFEST.json'),crossing_symbolic_sha256=GCHECK['source_sha256'],
              ratio_uncertainty='range of four corners of source error-total rectangle; no independent-Gaussian or confidence claim')
(INT/'conversion_analysis.json').write_text(json.dumps(analysis,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'ratios':ratios,'absolute_leading':{k:{s:r[s] for s in ['ten','inf','error']} for k,r in lead.items()},'boundary':boundary},ensure_ascii=False,indent=2))

# ------------------------------- PDF tables ---------------------------------
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from pypdf import PdfReader

for face,file in [('Body','times.ttf'),('Bold','timesbd.ttf')]:
    pdfmetrics.registerFont(TTFont(face,'C:/Windows/Fonts/'+file))
pdfmetrics.registerFont(TTFont('CN','C:/Windows/Fonts/msyh.ttc'))
pdfmetrics.registerFont(TTFont('CNBold','C:/Windows/Fonts/msyhbd.ttc'))
pdfmetrics.registerFontFamily('CN',normal='CN',bold='CNBold',italic='CN',boldItalic='CNBold')
W,H=A4;M=27;INK=HexColor('#182d3c');MUTED=HexColor('#52616c');LIGHT=HexColor('#edf2f5')
PDF=OUT/'FS_to_bootstrap_conversion_and_comparison.pdf'

def fmt(v,n=5):
    return f'{float(v):.{n}f}' if v is not None and np.isfinite(v) else '—'
def small(v):
    return f'{float(v):.3g}'
def est(v,e):
    if not e or abs(e)<1e-10:return fmt(v,4)
    d=max(0,min(5,1-math.floor(math.log10(abs(e)))))
    return f'{float(v):.{d}f}({round(abs(e)*10**d)})'
def cn(s):
    return str(s).translate(str.maketrans({'₀':'0','₁':'1','₂':'2','³':'3','⁻':'−','⁸':'8'}))

class Book:
    def __init__(self):
        self.c=canvas.Canvas(str(PDF),pagesize=A4,invariant=1)
        self.c.setTitle('Fuzzy sphere to SO(5) bootstrap: verified conversion coefficients and comparison')
        self.c.setAuthor('SO(5) blind-PD v0.3.0 / AutoEqu O5 VST')
        self.pages=0;self.overflows=[];self.started=False;self.rows79=0
    def page(self,title,sub,key):
        if self.started:self.footer();self.c.showPage()
        self.started=True;self.pages+=1
        self.c.bookmarkPage(key);self.c.addOutlineEntry(title,key,level=0,closed=False)
        self.c.setFont('CNBold',13);self.c.setFillColor(INK);self.c.drawString(M,H-34,cn(title))
        self.c.setFont('CN',7.7);self.c.setFillColor(MUTED);self.c.drawString(M,H-51,cn(sub))
        self.c.setStrokeColor(INK);self.c.setLineWidth(.5);self.c.line(M,H-61,W-M,H-61)
    def footer(self):
        self.c.setFont('CN',7);self.c.setFillColor(MUTED)
        self.c.drawString(M,22,'2026-10-21 · FS v0.3.0 → 指定 SO(5) VST Λ=19 · 不用数值接近程度确定换算因子')
        self.c.drawRightString(W-M,22,str(self.pages))
    def para(self,s,y,size=8.1,leading=12):
        p=Paragraph(cn(s),ParagraphStyle('n',fontName='CN',fontSize=size,leading=leading,wordWrap='CJK',textColor=INK))
        _,h=p.wrap(W-2*M,y-38)
        assert y-h>=40,(self.pages,y,h,s)
        p.drawOn(self.c,M,y-h)
        return y-h-7
    def heading(self,s,y):
        self.c.setFont('CNBold',9);self.c.setFillColor(INK);self.c.drawString(M,y,cn(s))
        return y-19
    def cell(self,s,x,y,w,size=8,font='Body',align='center'):
        s=cn(s) if font.startswith('CN') else str(s)
        sw=pdfmetrics.stringWidth(s,font,size)
        if sw>w-4:size*=(w-4)/sw
        if size<6.4:self.overflows.append((self.pages,s,size))
        self.c.setFont(font,size);self.c.setFillColor(INK)
        if align=='left':self.c.drawString(x+2,y,s)
        else:self.c.drawCentredString(x+w/2,y,s)
    def header(self,cols,widths,y,x=M):
        self.c.setFillColor(LIGHT);self.c.rect(x,y-5,sum(widths),17,stroke=0,fill=1)
        for s,w in zip(cols,widths):self.cell(s,x,y,w,7.6,'CNBold');x+=w
    def row(self,vals,widths,y,x=M,size=8.4):
        for v,w in zip(vals,widths):self.cell(v,x,y,w,size);x+=w
    def finish(self):
        self.footer();self.c.save();assert not self.overflows,self.overflows

b=Book()

def page_factors():
    b.page('表 1｜Fuzzy sphere → bootstrap 转换系数','以用户提供的 AutoEqu_O5_VST.txt 为准；数值运行固定 βvvt=1。','factors')
    y=b.para('<b>完整方向。</b>FS 中 λiso = cℓ Mℓ/(|ZO| CGiso)。令 gXYR=(dR/(dX dY))^(1/4)，'
             'hℓ=√[ℓ!/(2ℓ−1)!!]，则 <b>βboot = hℓ gXYR λiso</b>。'
             '三维时 hℓ cℓ=√(2ℓ+1)，故原始矩阵元路线为 <b>βboot = √(2ℓ+1) gXYR Mℓ/(|ZO| CGiso)</b>。'
             '已有 λiso 直接乘 hℓg；ZO、CG 和 cℓ 已包含在 λiso 中。相位未固定的行按模长理解。',H-77,8.2,12)
    y=b.heading('1a｜群论因子 gXYR（与 N 无关；维数取 SO(5) 的实际维数）',y-1)
    widths=[68,62,176,117,106]
    b.header(['外通道 XY','输出 R','gXYR 精确值','gXYR 数值','允许 ℓ'],widths,y)
    for r in conversion:
        y-=13.1
        b.row([r['pair'],r['rep'],r['exact'],fmt(r['group'],8),r['spin_selection']],widths,y,size=9)
    y-=21
    y=b.heading('1b｜空间自旋 block 因子 hℓ（目标 block 对角首项为 z^Δ）',y)
    widths=[43,100,128,120,138]
    b.header(['ℓ','κℓ=hℓ²','hℓ','hℓ 数值','hℓ cℓ'],widths,y)
    hs=['1','1','√(2/3)','√(2/5)','√(8/35)']
    for r in spin_table:
        y-=13
        b.row([r['l'],r['kappa'],hs[r['l']],fmt(r['factor'],8),f'√{2*r["l"]+1}'],widths,y,size=9)
    y-=21
    y=b.heading('1c｜五个标量坐标：有号对角路线的实际转换',y)
    widths=[74,132,163,160]
    b.header(['目标 β','FS 路线','β / λiso(FS)','数值'],widths,y)
    for key in ['svv','vvt','sss','stt','ttt']:
        r=lead[key];y-=14
        b.row(['β'+key,r['path'],r['exact'],fmt(r['factor'],8)],widths,y,size=9)
    y-=17
    y=b.para('<b>相位与核验。</b>ZS,raw=−1，因此 S 统一取 −OS；T 取 βvvt>0 的相位。此约定同时作用于 SVV、SSS、STT，'
             '不是逐项取绝对值。恒等算符给 βAA1=1；unitary CG 的 FS 值为 λiso(AA→1)=√dA。'
             '对本节 ℓ=0 的标量三点不变量，β=λ3j/(dX dY dR)^(1/4)，故输出表示的置换给相同标量 β。',y,7.8,11)
    b.para('<b>标签。</b>bootstrap 的 50、64、175、S84、S105 分别对应 30、35、81、35′、55；不能把标签数字当维数。'
           'even/odd 指自旋奇偶，不是空间宇称。上述因子由 identity、projector、mixed recoupling 和 single block 精确关系固定。',y,7.7,11)

def page_compare():
    b.page('表 2｜统一约定后的标量三点系数比较','指定点：Λ=19，Gvst34_3.95；Δv=0.599249，Δs=2.199219，Δt=1.421917。','comparison')
    y=b.para('FS 采用 v0.3.0 的整数 zonal 有号对角路线。下表 N≤10 一栏是<b>既有 N6–10 线性拟合的截距</b>，'
             '误差沿用 εtot=√(εmain²+δmodel²)，再乘精确转换因子。Bootstrap 绝对 β 由 EFM 的 Vθ 振幅 1.086334824 乘扫描坐标恢复；'
             '它是一个指定 gap 与有限 Λ 的解，没有附加统计误差。',H-77,8.1,12)
    y=b.heading('2a｜绝对 β（不先令 FS 的 βvvt=1）',y)
    widths=[56,94,137,120,122]
    b.header(['通道','FS N10','FS N≤10 → ∞','Bootstrap β','FS∞ / Boot −1'],widths,y)
    for key in ['svv','vvt','sss','stt','ttt']:
        r=lead[key];y-=18
        b.row([key,fmt(r['ten']),est(r['inf'],r['error']),fmt(ba[key],6),f'{100*(r["inf"]/ba[key]-1):+.1f}%'],widths,y,size=9.5)
    y-=21
    y=b.heading('2b｜与实际扫描坐标比较：ρ=β / βvvt',y)
    widths=[53,78,82,135,96,85]
    b.header(['ρ','FS N10','FS 截距比','源误差区间传播','Bootstrap ρ','中心差'],widths,y)
    for r in ratios:
        y-=19
        b.row([r['label'],fmt(r['ten']),fmt(r['inf']),f'[{r["lower"]:.4f}, {r["upper"]:.4f}]',fmt(r['bootstrap'],6),f'{r["relative_percent"]:+.1f}%'],widths,y,size=9)
    y-=17
    y=b.para('<b>比值误差。</b>先对 FS 的分子、分母各取源 εtot 区间，再取比值四个角点的最小/最大值；'
             '分母区间不跨零，不假设独立高斯误差。这是源敏感性区间的传播，不是置信区间。'
             '“截距比”并非逐 N 比值重新拟合；βvvt/βvvt 本身恒为 1。',y,7.9,11)
    y=b.heading('2c｜有限 N 提取路线差异（两条路线不强制合并）',y-1)
    widths=[53,112,112,126,126]
    b.header(['β','对角 N10','重排 N10','对角 ∞','重排 ∞'],widths,y)
    for r in alternatives:
        a=lead[r['label']];y-=17
        b.row([r['label'],fmt(a['ten']),fmt(r['ten']),est(a['inf'],a['error']),est(r['inf'],r['error'])],widths,y,size=9)
    y-=15
    y=b.para('重排路线依次为 φφ→S、φφ→T、ST→T，只能比模长。其 group 因子分别为 1/√5、14^(1/4)/√5、1。'
             '这些有限 N 差异反映插入算符、态投影及有限尺寸修正，不能通过再调一个归一化常数消除。',y,7.8,11)
    y=b.para('<b>SSS 特别标记。</b>统一 S 相位后，N5–7 的 SSS 为负，N8–10 为正。其截距和模型误差很大；'
             'FS∞ 的 SSS 比值约 1.075 与 N10 的 0.198 不应混同。STT、TTT 的 Bootstrap 值落入所列源区间传播；SVV 未落入。'
             '这些判断仅针对当前数据与模型，不能据此认证共同 CFT。',y,7.9,11)
    fields=pd.read_csv(FS.parent/'blind_v0.3.0_20261021_tables/T1_primary_spectrum.csv').set_index('blind_name')
    y=b.heading('2d｜两边的低谱位置（用于说明并非相同参数点）',y-1)
    widths=[53,112,126,112,126]
    b.header(['场','FS Δ10','FS Δ∞','Bootstrap Δ','Boot − FS∞'],widths,y)
    for label,bn,idx in [('φ',PH,0),('S',S,1),('T',T,2)]:
        f=fields.loc[bn];bv=float(BOOT['coordinates_exact_stored_strings'][idx]);y-=14
        b.row([label,fmt(f.Delta_N10),est(f.Delta_inf,f.err_with_model),fmt(bv,6),f'{bv-f.Delta_inf:+.5f}'],widths,y,size=8.7)
    b.para('本次未使用旧 0.607 点，也未混入其他论文的 stress 数值 0.351；未以能量接近自动认定高阶 EFM 根为同一算符。',y-17,7.7,11)

def page_raw():
    b.page('表 3｜从原始矩阵元出发的链条与自旋通道','原始路线只用于核对 Z、CG、自旋因子是否恰好使用一次；不覆盖冻结源数据。','raw_chain')
    y=b.para('<b>N10 台账。</b>ZO 是同一 N 的局域插入归一。S 插入先构成 M_S=β1 M1+β2 M2−&lt;OS&gt;vac &lt;Z|X&gt;，并实施 PH 偶投影；'
             'γ² 插入 Mφ=M1，QG 插入 MT=M1+M2。',H-77,8.1,12)
    widths=[110,155,110,154]
    b.header(['量','数值','量','数值'],widths,y)
    pairs=[('Zφ','Z_phi','ZT','Z_T'),('ZS,raw','Z_S_raw','<OS>vac','O_S_vacuum_expectation'),('β1','beta_1','β2','beta_2')]
    for a,ak,c,ck in pairs:
        y-=16;b.row([a,fmt(norm10[ak],9),c,fmt(norm10[ck],9)],widths,y,size=9)
    y-=19
    y=b.heading('3a｜N10 的 |βboot| = A × |Mℓ|（已作真空扣除）',y)
    widths=[73,52,65,93,110,136]
    b.header(['通道','分量','|CGiso|','|ZO|','β / λiso 系数','A 数值'],widths,y)
    for r in raw_table:
        y-=15
        b.row([r['channel'],r['sector'],fmt(r['CG_abs'],6),fmt(r['Z'],8),fmt(r['FS_to_beta'],8),fmt(r['raw_abs_multiplier'],6)],widths,y,size=8.9)
    y-=14
    y=b.para('这里的 A=√(2ℓ+1)g/(|ZO|·|CGiso|)；对于有号 S 对角路线，还需统一的 S 相位 −1。'
             'g、E0、α、生成元 c1/c2 已用于谱、态和 KK 判定，不是要再次乘入三点系数的因子。CG=0 的分量不能据此提取系数，亦不表示三点系数为零。',y,7.9,11)
    y=b.heading('3b｜自旋通道：与指定 EFM 边界根逐分量作条件比较',y)
    widths=[78,98,110,132,111]
    b.header(['通道','FS→β 因子','FS N10','FS N≤10 →∞','EFM 分量模'],widths,y)
    exact=[('(2/5)^(1/4)'),('√(2/15)'),('√(2/3)'),('1/√21')]
    for r,e in zip(boundary,exact):
        y-=17;b.row([r['channel'],e,fmt(r['ten']),est(r['inf'],r['error']),fmt(r['bootstrap'],6)],widths,y,size=9)
    y-=14
    y=b.para('<b>边界根限制。</b>S、ℓ=2 的 Δ=3 与 A、ℓ=1 的 Δ=2 是 gap 边界。扫描未施加 Ward 恒等式，'
             '这些 EFM 分量不能直接认证为满足 Ward 的应力张量/守恒流系数。源文件只保留最佳秩一近似向量，完整 residue matrix 与逐根 rank-one 诊断缺失。'
             '因此上表是同通道边界诊断，不据此标定转换因子。',y,7.8,11)
    y=b.para('<b>空间因子的独立检验。</b>单位 STF projector 的角向收缩为 κℓPℓ(cosθ)。对自由标量 Δ=1/2 的 spin-2 bilinear，'
             'canonical 系数平方为 3/8；对角首项归一为 1 的 block 系数为 (2/3)(3/8)=1/4，验证 h2=√(2/3)。',y,7.8,11)
    y=b.para('<b>输入与后端。</b>用户符号 crossing 当前 SHA256: '+GCHECK['source_sha256'][:16]+'…；数值文件 SHA256: '+GCHECK['actual_sha256'][:16]+'…。'
             '数值版为符号版删除第24行 H(sttt)，其余系数逐项差<4.3×10^(-137)。'
             '官方 scalar_blocks_mod 约定 G(z,z)~r^Δ；当前 AutoCB3 的 (4r)^Δ prefactor 给目标 z^Δ 首项。历史二进制 hash 未取得。',y,7.5,10.5)
    b.para('来源：AutoEqu_O5_VST.txt；SO5_vst_Gvst34_3.95_Gt32_Gother3_OPE_skydive.m；FS CONVENTION_v2/v3 与归一化台账；'
           '<link href="https://gitlab.com/suning-git/scalar-blocks-mod/-/raw/master/doc/conventions.tex" color="#275b7d">scalar_blocks_mod 官方约定</link>。',y,7.4,10)

def page_all79():
    b.page('表 4｜79 条已处理关键曲线：转换为目标 β','列出转换后的 N10 与原有 N≤10 外推；相位未固定的曲线只给模长。','key79')
    y=b.para('C 为本行从 λiso(FS) 到 β 的乘数，已包含 hℓ、g 和有号对角路线的共同 S 相位。'
             '非别名算符用 rep[ℓP,b] 表示，b 沿用冻结 primary 序号。τ=stress。',H-77,7.8,11)
    widths=[95,34,38,63,35]
    cols=['FS 路线','C','β10','β∞(εtot)','质量']
    gap=W-2*M-2*sum(widths)
    for panel in range(2):
        x0=M+panel*(sum(widths)+gap);b.header(cols,widths,y-13,x0)
        yy=y-31
        for j,r in enumerate(all79[panel*40:(panel+1)*40]):
            if j%2==0:b.c.setFillColor(HexColor('#f7f9fa'));b.c.rect(x0,yy-3,sum(widths),11.5,stroke=0,fill=1)
            b.row([r['channel'],f'{r["factor"]:.4f}',fmt(r['ten'],4),est(r['inf'],r['error']),r['quality']],widths,yy,x0,size=7.8)
            yy-=11.7;b.rows79+=1
    y=min(y-31-40*11.7,yy)-17
    y=b.para('<b>质量。</b>I/H 为整数/半整数路线。N10/全尺寸的 E 表示完整收缩，p 表示生产模式空间展开不完整；'
             'p 未量化的空间截断偏差未包含于 εtot。s 为保留符号的对角系数，其余为模长；m 为二次模型差大于主误差；C 为真空归一通道。'
             '三条 C 通道转换后均为 βAA1=1，提供直接数值检查。',y,7.8,11)
    y=b.para('<b>比较范围。</b>表2直接比较已识别外场三点结构；表3的高自旋根只作边界诊断。其余高阶 EFM 根缺乏同态身份认证，'
             '本表不把其 OPE 向量范数当某个分量，也不按最近 Δ 自动填入 Bootstrap 值。I/H 保持为独立路线。',y,7.8,11)
    b.para('<b>仍缺的分量。</b>35′–φ–35′ 和部分 35′–T–35′ 在现有 s1_s1 分量 CG=0；理论群论因子存在，但要提取数值需计算 s0_s2 的插入边。'
           '此处未把缺项填零。',y,7.7,11)

page_factors();page_compare();page_raw();page_all79();b.finish()
assert b.pages==4 and b.rows79==79
assert all(sha(FS/n)==h for n,h in manifest['outputs'].items())
assert sha(Path(GCHECK['source']))==GCHECK['source_sha256']
assert sha(Path(GCHECK['actual']))==GCHECK['actual_sha256']
pdf=PdfReader(PDF);assert len(pdf.pages)==4
assert all(len(p.extract_text())>500 for p in pdf.pages)
final=dict(pdf=str(PDF),pages=4,pdf_sha256=sha(PDF),group_channels=15,spin_factors=5,
           leading_scalar_triples=5,bootstrap_ratio_comparisons=4,key_curves_converted=79,
           source_unchanged=True,cell_overflows=b.overflows,group_checks=GCHECK,
           spin_checks='exact rational STF normalization, permutation fourth powers, GFF spin2 3/8 -> 1/4')
(INT/'final_audit.json').write_text(json.dumps(final,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in final.items() if k!='group_checks'},ensure_ascii=False,indent=2))
