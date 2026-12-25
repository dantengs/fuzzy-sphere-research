"""Independent audit of explicit paper multiplets and frozen generated families.
No nearest-integer or energy-nearest parent assignment is performed.
"""
from pathlib import Path
from collections import Counter, defaultdict
from decimal import Decimal
import csv, hashlib, json, math, re, sys

ROOT=Path(__file__).resolve().parent
TEX=Path(r'E:/CodeXFiles/fuzzy sphere技术学习/dqcp_reproduction/paper_reader/source/paper_round_1_0929_clean.tex')
SRC=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.0_20261021')
text=TEX.read_text(encoding='utf-8');lines=text.splitlines()
start=next(i for i,s in enumerate(lines) if r'\label{tbl:full_spec}' in s)
end=next(i for i in range(start,len(lines)) if r'\end{table*}' in lines[i])
pattern=re.compile(r'^\s*\$(\d+)\$\s*&\s*\$([+-])\$\s*&\s*\$\\mathbf\{([^}]+)\}\s*\$\s*&\s*\$(\d+\.\d+)\$\s*&\s*([PD]?)\s*\\\\')
parsed=[]
for i in range(start,end):
    m=pattern.match(lines[i])
    if m:
        L,P,rep,D,kind=m.groups()
        parsed.append(dict(L=int(L),P=P,rep=rep,Delta=D,kind=kind,line=i+1,
                           source_line=lines[i].strip(),ends_family=r'\cline{4-4}' in lines[i]))
# Integer levels from explicit derivative content and the stated multiplet,
# not by minimizing Delta_D-Delta_P-n. Repeated scalar spins differ by boxes.
specs=[
 ('S',('1',0,'+','2.831'),[(1,1,'+'),(2,2,'+'),(2,0,'+')]),
 ('stress',('1',2,'+','3.000'),[(1,3,'+'),(1,2,'-'),(2,3,'-'),(2,2,'+')]),
 ('phi',('5',0,'-','0.585'),[(1,1,'-'),(2,2,'-'),(2,0,'-'),(3,3,'-'),(3,1,'-'),(4,2,'-'),(4,0,'-')]),
 ('J',('10',1,'+','2.000'),[(1,2,'+'),(1,1,'-'),(2,3,'+'),(2,2,'-'),(2,1,'+'),(3,3,'-'),(3,2,'+'),(3,1,'-')]),
 ('T',('14',0,'+','1.458'),[(1,1,'+'),(2,2,'+'),(2,0,'+'),(3,3,'+'),(3,1,'+'),(4,2,'+')]),
]
paper=[]
for family,key,derivatives in specs:
    j=next(j for j,r in enumerate(parsed) if (r['rep'],r['L'],r['P'],r['Delta'])==key and r['kind']=='P')
    parent=parsed[j];daughters=[]
    for r in parsed[j+1:]:
        assert r['kind']=='D' and r['rep']==parent['rep'],(family,r)
        daughters.append(r)
        if r['ends_family']:break
    assert len(daughters)==len(derivatives),(family,len(daughters))
    for d,(level,L,P) in zip(daughters,derivatives):
        assert (d['L'],d['P'])==(L,P),(family,d)
        delta=Decimal(d['Delta'])-Decimal(parent['Delta'])
        deviation=delta-Decimal(level)
        paper.append(dict(family=family,rep=parent['rep'],parent_L=parent['L'],parent_P=parent['P'],
            parent_Delta=float(parent['Delta']),descendant_L=L,descendant_P=P,descendant_Delta=float(d['Delta']),
            level=level,gap=float(delta),deviation=float(deviation),
            parent_source_line=parent['line'],descendant_source_line=d['line'],
            parent_source_text=parent['source_line'],descendant_source_text=d['source_line'],
            rounding_uncertainty_bound=0.001,beyond_rounding=abs(deviation)>Decimal('0.001')))

def stats(rows,key='deviation'):
    v=[float(r[key]) for r in rows]
    return dict(count=len(v),minimum=min(v),maximum=max(v),max_absolute=max(abs(x) for x in v),
                rms=math.sqrt(sum(x*x for x in v)/len(v)),mean_absolute=sum(abs(x) for x in v)/len(v))
paperstats=stats(paper)
paperstats['by_family']={name:stats([r for r in paper if r['family']==name]) for name,_,_ in specs}
paperstats['by_level']={str(n):stats([r for r in paper if r['level']==n]) for n in sorted(set(r['level'] for r in paper))}
paperstats['beyond_rounding_count']=sum(r['beyond_rounding'] for r in paper)

# Table V: row contains 3 groups x 5 sizes, ordered N10,N9,N8,N7,N6.
scan_start=text.index(r'\caption{The scaling dimensions of several operators')
scan_end=text.index(r'\label{tbl:spec_scan}',scan_start)
scanlines=text[scan_start:scan_end].splitlines();numeric=[]
for s in scanlines:
    vals=re.findall(r'\$(\d+\.\d+)\$',s)
    if len(vals)==16:numeric.append([Decimal(x) for x in vals])
assert len(numeric)==14
scan=[]
for block in range(2):
    for data in numeric[7*block:7*(block+1)]:
        g=data[0]
        for group in range(3):
            label=('stress_dimension','phi_gradient_gap','phi_spin2_level2_gap','J_curl_dimension','J_spin2_dimension','T_gradient_gap')[3*block+group]
            for j,n in enumerate([10,9,8,7,6]):
                value=data[1+5*group+j]
                if label=='stress_dimension':continue
                parent=Decimal(2) if label.startswith('J_') else None
                level=2 if label=='phi_spin2_level2_gap' else 1
                gap=value-parent if parent is not None else value
                scan.append(dict(N=n,g=float(g),quantity=label,tabulated_value=float(value),
                    parent_Delta=float(parent) if parent is not None else None,level=level,gap=float(gap),
                    deviation=float(gap-level),rounding_uncertainty_bound=0.0005))
assert len(scan)==175

def readcsv(name):return list(csv.DictReader((SRC/name).open(encoding='utf-8-sig')))
prim=readcsv('primaries_per_N.csv');copies=readcsv('primary_modes_all_copies.csv');families=readcsv('family_spans.csv')
pid_phys={(r['N'],r['pid']):r['phys_id'] for r in copies}
phys={r['phys_id']:r for r in prim}
familynames={'T0041':'phi','T0002':'S','T0085':'T'}
local=[]
for f in families:
    p=phys[pid_phys[(f['N'],f['parent_pid'])]]
    if p['track_id'] not in familynames:continue
    assert int(f['parent_L'])==0
    d={k:float(f[k]) for k in ['Delta_parent','Delta_mean','Delta_spread','level_deviation','min_singular','next_singular','sector_leak']}
    assert abs(d['Delta_mean']-d['Delta_parent']-int(f['level'])-d['level_deviation'])<1e-12
    local.append(dict(N=int(f['N']),family=familynames[p['track_id']],parent_track=p['track_id'],parent_pid=int(f['parent_pid']),
        parent_phys_id=p['phys_id'],block=f['block'],L=int(f['L']),level=int(f['level']),rank=int(f['rank']),
        rank_ambiguous=f['rank_ambiguous']=='True',parent_kappa_stable=p['stable_kappa_x3']=='True',**d))
reference=[r for r in local if r['block']=='s0_s0']
lowreference=[r for r in reference if (r['level'],r['L']) in [(1,1),(2,0),(2,2)]]
assert len(lowreference)==54
localstats={str(n):stats([r for r in reference if r['N']==n],'level_deviation') for n in range(5,11)}
result=dict(
    paper=dict(url='https://arxiv.org/pdf/2306.16435v2',table='VI',pdf_page_1based=16,N=10,g=0.9437,
        local_tex=str(TEX),local_tex_sha256=hashlib.sha256(TEX.read_bytes()).hexdigest(),
        source_verification='All 28 selected entries checked against v2 PDF extracted Table VI; local TeX has explicit cline family separators.',
        caveats=['Subset of five explicitly grouped low families, not all 76 paper descendants.',
                 'Derivative levels assigned from scalar derivative towers and conserved J/stress descendant spin/parity content and table order, not nearest-integer energy matching.',
                 'Paper Table IV contains representation/Casimir degeneracies; low-order gap scan is Table V.',
                 'Appendix B prose has a stale N8 caption reference; actual Table VI caption says N10,g=.9437.',
                 'Table V b/c spin labels are transposed relative to derivative labels; this audit uses derivative definitions and intended levels, not those two bracket labels.',
                 'Approximate spacing is consistent with the paper stated approximate conformal symmetry; classification disagreement with later KK does not prove the paper assignment wrong.'],
        pairs=paper,statistics=paperstats),
    table_V=dict(pdf_page_1based=15,rows=scan,all_gap_statistics=stats(scan),
                 statistics_by_g={str(g):stats([r for r in scan if r['g']==g]) for g in sorted(set(r['g'] for r in scan))}),
    frozen_local=dict(source=str(SRC),quantity='mean dimension of generated descendant subspace, not individual raw eigenlevel',
        Delta_spread_definition='spread of expectation values across orthonormal family basis vectors; rank1 spread=0 does not mean zero energy variance',
        note='Family parent linked through N,pid->phys_id->track_id; all local blocks retained, s0_s0 separately selected for one-copy comparisons.',
        all_copy_family_rows=local,s0_s0_low_order=lowreference,s0_s0_statistics_per_N=localstats,
        sha256={name:hashlib.sha256((SRC/name).read_bytes()).hexdigest() for name in ['primaries_per_N.csv','primary_modes_all_copies.csv','family_spans.csv']}),
    conclusion='Neither paper N10 raw spectra nor locally generated finite-N family mean dimensions have strictly integer primary-descendant gaps. Differences greatly exceed 3-decimal rounding.'
)
(ROOT/'descendant_integer_spacing_audit.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8');print(json.dumps(paperstats,ensure_ascii=False,indent=2))
    for r in lowreference:
        if r['N']==10:print({k:r[k] for k in ['family','level','L','Delta_parent','Delta_mean','level_deviation','Delta_spread']})
