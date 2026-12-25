"""Independent verifier of the data worker's outputs; writes QA only."""
from pathlib import Path
import csv,json,math,collections,hashlib,re
R=Path(__file__).resolve().parents[2]; O=Path(__file__).resolve().parent
def rows(p):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
worker=R/'ope_alignment_20261108/worker'
data=rows(worker/'all_routes_alignment.csv')
cache={};errs=[];tiny_changes=[];unique=set()
snap=json.loads((R/'source_data/frozen_FS.json').read_text(encoding='utf-8'))
accepted={a['ope_id']:a for a in snap['ope']['accepted']}
expected={(a['ope_id'],str(n)) for a in accepted.values() for n in a['Ns']}
observed=set();strictlines=set()
for i,r in enumerate(data,2):
 p=Path(r['source_file'])
 if p.suffix=='.json':
  j=json.loads(p.read_text(encoding='utf-8')); srciso=j['values']['lambda_iso'];c=math.sqrt(3);calc=c*j['values']['abs_ME']/j['normalization']['Z_phi']*math.sqrt(2)
  assert abs(srciso-calc)<1e-12
  assert r['N']=='12' and r['exchange_spin']=='1' and r['exchange_rep']=='10'
 else:
  if p not in cache:cache[p]=rows(p)
  line=int(r['source_key'].rsplit(':',1)[1]);s=cache[p][line-2]
  assert (str(p),line) not in unique
  unique.add((str(p),line))
  assert s['N']==r['N'] and s['route']==r['insertion'] and s['rank']==r['rank']
  if r['phase']=='signed_diagonal_same_state':assert s['phase_convention']==r['phase']
  assert s['cg_status']=='supported' and s['parity_allowed']=='True' and s['Bose_forbidden']=='False'
  for k,sk in [('me','me'),('Z_normalization','normalization_Z_used'),('cg_iso','cg_iso'),('c_r','spin_factor')]:assert float(r[k])==float(s[sk])
  rank=int(r['rank']);c=math.sqrt(math.prod(range(1,2*rank+2,2))/math.factorial(rank))
  assert abs(c-float(r['c_r']))<1e-12
  calc=c*float(s['me'])/float(s['normalization_Z_used'])/float(s['cg_iso'])
  srciso=float(s['lambda_iso_signed'] if r['phase']=='signed_diagonal_same_state' else s['lambda_iso_magnitude'])
  if r['phase']!='signed_diagonal_same_state':calc=abs(calc)
  if r['catalogue']=='retained_cross_size_76_routes':
   a=accepted[r['route_id']];n=r['N'];assert a['per_N_row_reference'][n]==r['source_key'];assert a['X_spectrum_id']==r['X_identity'] and a['Z_spectrum_id']==r['Z_identity'];assert s['X_track']==r['X_track'] and s['Z_track']==r['Z_track'];assert r['phase']==a['phase_convention'];assert abs(float(r['lambda_iso'])-a['values'][n])<1e-12;observed.add((r['route_id'],n))
  else:
   strictlines.add(line);assert s['X_phys_id']==r['X_phys_id'] and s['Z_phys_id']==r['Z_phys_id']
  if float(r['lambda_iso'])!=srciso:tiny_changes.append(abs(float(r['lambda_iso'])-srciso))
 assert abs(calc-float(r['lambda_iso']))<1e-9,(i,calc,r['lambda_iso'])
 errs.append(abs(calc-float(r['lambda_iso'])))
 if r['alignment_status']=='aligned_magnitude_or_saved_signed':
  # All retained beta entries are scalar-source extraction, no spinful-leg recoupling.
  if r['X_spin']:assert r['X_spin']=='0' and r['rank']==r['Z_spin']
  if r['X_rep']:
   dim=lambda x:int(x.replace('p',''))
   g=(dim(r['Z_rep'])/(dim(r['X_rep'])*{'phi':5,'S':1,'T':14}[r['insertion']]))**.25
  else:g=(10/25)**.25
  assert abs(g-float(r['group_factor']))<1e-14
  assert abs(float(r['beta'])-g*float(r['lambda_iso']))<1e-12
  ell=int(r['exchange_spin']);h=math.sqrt(math.factorial(ell)/math.prod(range(1,2*ell,2)))
  assert abs(float(r['old_beta'])-h*float(r['beta']))<1e-12
  assert r['phase'] in ['signed_diagonal_same_state','magnitude_phase_not_fixed']
 else:assert not r['beta'] and not r['group_factor']
assert len(data)==687 and observed==expected and strictlines==set(range(2,179))

# Independent reproduction of every publication cell, using the worker's claimed
# source anchors but the original immutable rows and exact analytical c_r and G.
def source_beta(anchor):
 path,key=anchor.split('#');p=Path(path)
 if p.suffix=='.json':
  j=json.loads(p.read_text(encoding='utf-8'));return j['values']['lambda_iso']*(2/5)**.25,1
 s=cache[p][int(key.rsplit(':',1)[1])-2]
 dim={0:1,2:5,3:10,5:14,6:35,8:35,9:30,10:81,14:55}
 g=(dim[int(float(s['Z_C2']))]/(dim[int(float(s['X_C2']))]*{'phi':5,'S':1,'T':14}[s['route']]))**.25
 rank=int(s['rank']);c=math.sqrt(math.prod(range(1,2*rank+2,2))/math.factorial(rank))
 v=c*float(s['me'])/float(s['normalization_Z_used'])/float(s['cg_iso'])
 if s['phase_convention']!='signed_diagonal_same_state':v=abs(v)
 return v*g,int(s['Z_L'])
cells=rows(worker/'publication_cells.csv');errorcells=[]
for cell in cells:
 anchors=cell['source_keys'].split(' / ');a,l=source_beta(anchors[0]);b=source_beta(anchors[1])[0] if len(anchors)==2 else 1
 assert abs(a/b-float(cell['new_full_precision']))<1e-10
 assert abs(float(cell['new_display'])-a/b)<=.0005+1e-13
 old_line=Path(cell['old_display_source']).read_text(encoding='utf-8').splitlines()[int(cell['old_display_line'])-1]
 sizes=[12,11,10] if cell['table_label']=='tab:ope' else [12,11]
 old_text=old_line.split('&')[-len(sizes):][sizes.index(int(cell['N']))]
 old_number=re.search(r'(?<!\d)(\d+\.\d+|\d+)',old_text)[1]
 assert old_number==cell['old_display'],('old actual TeX',cell)
 if cell['quantity']=='higher_phi_phi_10':
  p,key=anchors[0].split('#');s=cache[Path(p)][int(key.rsplit(':',1)[1])-2]
  assert s['Z_track']=='T0066' and s['Z_blind_name']=='10|L1|P+1|b3' and 4.50<float(s['Z_Delta'])<4.52
  assert cell['old_display']=='0.049' and cell['new_display']=='0.049'
assert len(cells)==53
counts=collections.Counter(r['alignment_status'] for r in data)
low=collections.defaultdict(set)
for r in data:
 if r['catalogue']=='retained_cross_size_76_routes':low[r['alignment_status']].add(r['route_id'])
report={'verdict':'PASS for arithmetic, source coverage and identified publication cells; phase and historical binary scope remain conditional','outputs_sha256':{p.name:sha(p) for p in [worker/'all_routes_alignment.csv',worker/'publication_cells.csv']},'observations':len(data),'low_N_routes':len(accepted),'low_N_route_observations':len(expected),'N12_strict_entries':len(strictlines),'adopted_current':1,'alignment_observation_counts':dict(counts),'low_N_route_counts':{k:len(v) for k,v in low.items()},'max_direct_ME_replay_abs_error':max(errs),'source_lambda_last_digit_changes':len(tiny_changes),'source_lambda_max_change':max(tiny_changes,default=0),'publication_cells':len(cells),'actual_TeX_old_display_checks':len(cells),'higher_10_b3_identity_verified':True,'limitations':['No independent global mixed relative-phase certificate; compare magnitudes except existing signed diagonal scalar paths.','396 aligned observations are not 396 independent structures; conjugate and symmetry-copy identities remain linked.','Historical executable/cache hash binding not supplied.','N12 strict catalogue coverage does not authorize supplementation by N10/N11.','No new external spinning tensor conversion has been approved.']}
(O/'worker_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
