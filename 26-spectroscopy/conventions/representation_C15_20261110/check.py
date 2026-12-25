from pathlib import Path
import csv,json,hashlib
from fractions import Fraction as F
O=Path(__file__).resolve().parent;R=O.parent
source=R/'dqcp-vst-mixing-data/fuzzy_sphere/raw/tcc_production/N10/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N10/spectrum.tsv'
rows=[]
for line,r in enumerate(csv.DictReader(source.open(),delimiter='\t'),2):
    if any(abs(float(r['energy'])-e)<1e-10 for e in [22.671820818588717,23.42951178085949]):rows.append(dict(line=line,**r))
def branch(a,b):
    l1=F(a)+F(b,2);l2=F(b,2);RR=(l1+l2)/2;SS=(l1-l2)/2
    return [(RR-F(n+m,2),SS+F(n-m,2)) for n in range(int(2*(RR-SS))+1) for m in range(int(2*SS)+1)]
branches={84:branch(0,6),154:branch(3,2)}
for dim,bs in branches.items():assert sum((2*x+1)*(2*y+1) for x,y in bs)==dim
for r in rows:
    sector=(F(r['sA']),F(r['sB']));r['allowed_candidates']=[d for d,bs in branches.items() if sector in bs]
assert len(rows)==8
for L in [1,2]:
    rr=[r for r in rows if int(r['L'])==L];assert len(rr)==4
    assert set.intersection(*(set(r['allowed_candidates']) for r in rr))=={154}
data=dict(conclusion='Both Table II N10 levels are dimension 154, B2 Dynkin [3,2].',source=str(source),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),raw_records=rows,branches={str(k):[[str(x),str(y)] for x,y in v] for k,v in branches.items()},branch_reference='Caprio et al., arXiv:1006.2875, Eq. (25)')
(O/'verification.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
(O/'核查结论.txt').write_text('''Table II 两个 C2=15 能级的原始数据核查
结论：两者均为154维表示，B2 Dynkin标签[3,2]；先前写84/154不正确。
N10, L=1: E=22.671820818588717, Delta=5.760266060034748。
N10, L=2: E=23.42951178085949, Delta=6.226836884400087。
两个能级均在(0,1)、(1,1)、(1,2)、(2,2)内部SU2子群扇区出现，能量在约4e-14内一致，Casimir=15。
84=[0,6]的SO4分支只含sA+sB=3，排除原始数据中的(0,1)、(1,1)、(2,2)。154=[3,2]允许这些扇区。
因此已有原始数据足以排除84；不需要新计算四阶Casimir。
旧kkstage.jl的so5_types(c)只输入Casimir值，没有结合sA,sB，所以在SO5_irrep_types列机械输出两个候选。表格生成脚本随后保留C2=15；此前助手又直接换成84/154，遗漏了子群分支信息。
原始数据未改写。verification.json保留8条原始记录、源文件哈希和两个表示的完整分支清单。
''',encoding='utf-8')
print(data['conclusion']);print('Verified raw rows:',[r['line'] for r in rows])
