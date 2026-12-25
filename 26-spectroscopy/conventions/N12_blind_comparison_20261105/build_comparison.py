from pathlib import Path
import csv, json, re, hashlib, collections

ROOT = Path(__file__).resolve().parent
A = Path(r'E:/CodeXFiles/fuzzy sphere计算事务/N12_latest_blind_20261028')
B = Path(r'E:/CodeXFiles/SO5 DQCP fuzzy sphere/.n12-blind-weighted-kk/analysis/n12_blind_switch_kk_v3')
MANUSCRIPT = ROOT.parent/'manuscript_ch4_appendix_merge_20261105/project/appendix_reviewed_N12.tex'

def read(p):
    return list(csv.DictReader(p.open(encoding='utf-8-sig', newline='')))

def dump_csv(name, rows):
    with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

old=read(A/'results/gate090/run/raw_levels_classified.csv')
review={r['phys_level_key']:r for r in read(A/'results/gate090/levels_reviewed.csv')}
states=read(B/'results/states.csv')
new=read(B/'family/coherent/results/state_families.csv')
test_region={(r['block'],int(r['raw_index'])):r['test_region']=='True' for r in read(B/'family/coherent/results/state_table.csv')}
modes=read(B/'results/mode_levels.csv')
si={(r['block'],int(r['raw_index'])):r for r in states}
ni={(r['block'],int(r['raw_index'])):r for r in new}
mi={(r['block'],int(r['dominant_index'])):r for r in modes if r['kind']=='concentrated'}
assert len(old)==264 and len(ni)==192 and len(si)==264

fine_codes={'primary':'P','descendant':'D','mixed_primary_descendant':'M',
            'primary_uncertain_window':'W','primary_resolved':'R',
            'nonprimary_partial_family_coverage':'F','nonprimary_no_family_coverage':'F',
            'descendant_uncertain_window':'W'}
new_codes={'primary':'P','descendant':'D','mixed':'M','uncovered':'U','method_dependent':'S'}
rows=[];ct=collections.defaultdict(collections.Counter)
for r in old:
    k=(r['block']+'_L'+r['L'],int(r['block_index']))
    s=si[k];n=ni.get(k);rv=review[r['phys_level_key']]
    assert abs(float(r['Delta'])-float(s['delta']))<1e-12
    assert int(r['C2'])==int(s['so5_c2']) and r['P']==s['P'] and r['X']==s['X']
    if n:
        assert abs(float(r['Delta'])-float(n['delta']))<5e-10
        assert n['P']==r['P'] and n['so5_c2']==r['C2']
    ac='P' if rv['reviewed_class']=='primary' else 'D' if rv['reviewed_class']=='descendant' else '-'
    bc=new_codes[n['consensus']] if n else 'V' if float(r['Delta'])==0 else 'X'
    ct[ac][bc]+=1
    mm=mi.get(k)
    display_rep="35'" if r['rep']=='35p' else n['dim'] if r['rep'].startswith('C2=') else r['rep']
    rows.append(dict(phys_level_key=r['phys_level_key'],block=k[0],raw_index=k[1],
       rep=display_rep,source_rep_A=r['rep'],L=int(r['L']),P=int(r['P']),C2=int(r['C2']),X=int(r['X']),
       Delta=float(r['Delta']),A_publication=ac,A_detail=fine_codes[rv['reviewed_class']],
       A_reviewed_class=rv['reviewed_class'],A_window_status=rv['window_status'],
       A_wP=float(r['w_primary']),A_wD=float(r['w_descendant']),A_parent_weight=float(r['parent_weight']),
       A_wP_clean=float(r['w_primary_clean']),B=bc,B_Psupport=s.get('support',''),
       B_status=s['status'],B_frontier=float(s['frontier']),
       B_wP_K_hard=s.get('hard_weight_central',''),
       B_wP_coherent_hard=n['hard_primary_weight'] if n else '',
       B_coverage_hard=n['hard_coverage'] if n else '',
       B_top_family=n['hard_top1_family'] if n else '',
       B_top_level=n['hard_top1_level'] if n else '',
       B_top_share=n['hard_top1_share'] if n else '',
       B_test_region=test_region.get(k,False),
       B_mode_Delta=mm['mode_delta'] if mm else '',
       B_mode_sigma_Delta=mm['sigma_delta'] if mm else '',
       B_hard_label=n['hard_label'] if n else '',
       B_switch025_label=n['switch_0.25_label'] if n else '',
       B_switch050_label=n['switch_0.50_label'] if n else ''))

# Verify the actual publication table, rather than assuming that source classes
# or historical aggregate counts equal its displayed P/D convention.
tex=MANUSCRIPT.read_text(encoding='utf8')
cells=re.findall(r'\\cmpcell\{(.*?)\}(?=\s*&|\s*\\\\)',tex)
assert len(cells)==264*4, len(cells)
parsed=[]
for i in range(0,len(cells),4):
    lp,rep,delta,cl=cells[i:i+4]
    lm=re.search(r'(\d)\^\{([+-])\}',lp)
    rp=re.search(r'\\rep\{([^}]+)\}',rep)
    assert lm and (rp or 'C_2=' in rep),(lp,rep)
    rr=rp[1]+('p' if '\\prime' in rep else '') if rp else re.search(r'C_2=(\d+)',rep)[0].replace('C_2','C2')
    parsed.append((int(lm[1]),1 if lm[2]=='+' else -1,rr,float(re.match(r'[0-9.]+',delta)[0]),cl))
pending=rows.copy()
for ell,p,rep,d,c in parsed:
    matches=[r for r in pending if r['L']==ell and r['P']==p and (r['source_rep_A']==rep or r['source_rep_A'].startswith(rep+'{')) and abs(r['Delta']-d)<0.000501]
    assert len(matches)==1,(ell,p,rep,d)
    assert matches[0]['A_publication']==c
    pending.remove(matches[0])
assert not pending

rep_order={'1':0,'5':1,'10':2,'14':3,'30':4,'35':5,"35'":6,'55':7,'81':8,'91':9,'105':10,'154':11}
rows.sort(key=lambda r:(rep_order.get(r['rep'],100+int(r['rep'].replace("'",''))),r['L'],r['Delta']))
dump_csv('N12_comparison_full_precision.csv',rows)
dump_csv('classification_transitions.csv',[dict(A=a,**{b:ct[a][b] for b in ['P','D','M','U','S','X','V']}) for a in ['P','D','-']])
extra=[r for r in rows if r['B']=='P' and r['A_publication']!='P']
assert len(extra)==3 and all(r['A_detail']=='W' for r in extra)
assert ct['P']=={'V':1,'P':44}
assert sum(r['B_test_region'] for r in rows)==97

def rep_tex(r):return r'\mathbf{'+r['rep'].replace("'",r"}^{\prime")+'}' if "'" in r['rep'] else r'\mathbf{'+r['rep']+'}'
def lp(r):return f"{r['L']}^{{{'+' if r['P']>0 else '-'}}}"
def fmt(x):return '-' if x=='' else f'{float(x):.3f}'
def name(r):
    rr=(r['rep'],r['L'],r['P']);d=r['Delta']
    special={('5',0,-1):(0.58991,r'\phi'),('14',0,1):(1.46950,'t'),('1',0,1):(2.81584,'s'),
       ('10',1,1):(2.0,'J'),('1',2,1):(3.0,r'T_{\mu\nu}'),('30',0,-1):(2.5918,r'M_{6\pi}'),
       ('55',0,1):(3.9258,r'M_{8\pi}'),('1',0,-1):(5.3034,'S^-')}
    if d==0:return r'\mathbf{1}'
    if rr in special and abs(d-special[rr][0])<0.001:return special[rr][1]
    return ''

lines=[]
for r in rows:
    a=r['A_publication'];status=r['A_detail'] if a=='-' else ''
    lines.append(' & '.join(['$'+name(r)+'$' if name(r) else '', '$'+rep_tex(r)+'$', '$'+lp(r)+'$',f"{r['Delta']:.3f}",a,status,r['B'],fmt(r['A_wP']),fmt(r['A_wD']),fmt(r['B_wP_coherent_hard']),fmt(r['B_coverage_hard']),fmt(r['B_top_share'])])+r' \\')
(ROOT/'catalogue_rows.tex').write_text('\n'.join(lines)+'\n',encoding='utf8')

selected=[]
for r in extra:
    selected.append(' & '.join(['$'+rep_tex(r)+'$','$'+lp(r)+'$',f"{r['Delta']:.4f}",fmt(r['A_wP']),fmt(r['B_wP_coherent_hard']),fmt(r['B_coverage_hard']),fmt(r['B_mode_Delta'])])+r' \\')
(ROOT/'selected_rows.tex').write_text('\n'.join(selected)+'\n\\bottomrule\n',encoding='utf8')
distributed=[]
for r in modes:
    if r['kind']!='dispersed':continue
    display={'rep':"35'" if r['dim']=='35' and r['irrep']=='(2,2)' else r['dim']}
    distributed.append(' & '.join(['$'+rep_tex(display)+'$',f"${r['L']}^{{{'+' if int(r['P'])>0 else '-'}}}$",*[f"{float(r[c]):.3f}" for c in ['mode_delta','sigma_delta','dominant_delta','dominant_weight']]])+r' \\')
assert len(distributed)==13
(ROOT/'dispersed_rows.tex').write_text('\n'.join(distributed)+'\n\\bottomrule\n',encoding='utf8')
dump_csv('distributed_modes_full_precision.csv',[r for r in modes if r['kind']=='dispersed'])

source_paths=[A/'results/gate090/run/raw_levels_classified.csv',A/'results/gate090/levels_reviewed.csv',
 A/'PREANALYSIS_PLAN.json',A/'threshold_from_raw.json',MANUSCRIPT,
 B/'protocol.md',B/'freeze.json',B/'results/states.csv',B/'results/mode_levels.csv',
 B/'family/coherent/protocol.md',B/'family/coherent/freeze.json',B/'family/coherent/results/state_families.csv',
 B/'family/coherent/results/summary.json',B/'family/coherent/results/readout.json',B/'family/coherent/results/state_table.csv']
source_hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths}
freeze=json.loads((B/'freeze.json').read_text(encoding='utf8'))
for rel,expected in freeze['inputs'].items():
    assert hashlib.sha256((A/'inputs'/rel).read_bytes()).hexdigest()==expected,rel
assert hashlib.sha256((A/'threshold_from_raw.json').read_bytes()).hexdigest()==freeze['threshold_file']['sha256']
qa={'raw_levels':264,'nonvacuum':263,'common_eligible':192,'excluded_nonvacuum':71,'vacuum':1,
    'B_frozen_input_files_verified':len(freeze['inputs']),'B_frozen_threshold_verified':True,
    'exact_index_matching':True,'max_energy_difference':max(abs(float(r['Delta'])-float(si[(r['block'],r['raw_index'])]['delta'])) for r in rows),
    'current_publication_all_264_cells_verified':True,'transition_counts':{a:dict(v) for a,v in ct.items()},
    'same_primary_nonvacuum':44,'new_primary_from_window_uncertain':3,'strict_D_to_P':0,
    'test_region':97,'analysis_parameters_changed':False,'scientific_pipeline_rerun':False,
    'source_sha256':source_hashes}
(ROOT/'QA_data.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in qa.items() if k!='source_sha256'},ensure_ascii=False,indent=2))
