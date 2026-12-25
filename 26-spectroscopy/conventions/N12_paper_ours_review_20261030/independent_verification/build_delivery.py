"""Source-grounded reporting only: no spectrum or generator computation."""
from pathlib import Path
import csv,json,shutil,hashlib,collections
R=Path(__file__).resolve().parent;D=R/'data';A=R/'audit';D.mkdir(exist_ok=True);A.mkdir(exist_ok=True)
ROOT=R.parent
S=Path('E:/CodeXFiles/fuzzy sphere计算事务/N12_latest_blind_20261028')
inputs={
 'N12_display_source.csv':ROOT/'N12_full_spectrum_tableVI_20261030/data/N12_complete_display_ledger.csv',
 'N10_paper_comparison.csv':ROOT/'spectrum_tableVI_style_20261030/data/N10_current_reference_comparison.csv',
 'N10_N11_formal.csv':ROOT/'manuscript_merge_20261030/data/N10_N11_formal_low_spin_spectrum.csv',
 'tracks.csv':ROOT/'manuscript_merge_20261030/data/frozen_primary_tracks.csv',
 'N12_modes.csv':ROOT/'manuscript_merge_20261030/data/N12_all_projected_modes_evidence.csv',
 'old_four_dual.csv':ROOT/'tableVI_N11_N12_conflict_checked_20261025/N10_N12_PD_conflicts_gate090.csv',
 'run_raw.csv':S/'results/gate090/run/raw_levels_classified.csv',
 'run_conflicts.csv':S/'results/gate090/run/descendant_span_conflicts.csv',
 'run_dropped.csv':S/'results/gate090/run/descendant_span_dropped.csv',
 'S3_raw.csv':S/'results/gate090/resolve/S3_raw_copies_resolved.csv',
 'S3_modes.csv':S/'results/gate090/resolve/S3_modes_resolved.csv',
 'T7_raw.csv':S/'results/gate090/harden/T7_levels_revised.csv',
 'T3_raw.csv':S/'results/gate090/harden/T3_window_shrink_raw.csv',
 'T3_modes.csv':S/'results/gate090/harden/T3_window_shrink_modes.csv'}
for n,p in inputs.items():
 if not (D/n).exists():shutil.copy2(p,D/n)
evidence={
 'descspan.py':S/'source_snapshot/blindpd/descspan.py',
 'resolve_s3.py':S/'source_snapshot/blindpd/resolve_s3.py',
 'spectrum.py':S/'source_snapshot/blindpd/spectrum.py',
 'current_gate090.json':S/'config/gate090.json',
 'rules.json':S/'source_snapshot/config/descendant_span_v1.json',
 'release.md':Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline_v0.5.0_20261025/docs/RELEASE_v0.5.0.md'),
 'frozen_rules.md':Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline_v0.5.0_20261025/docs/RULES_descendant_span_v1.md')}
for n,p in evidence.items():
 if not (A/n).exists():shutil.copy2(p,A/n)
def read(n):
 with (D/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(n,rr):
 keys=list(dict.fromkeys(k for x in rr for k in x))
 with (D/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rr)

# Preserve original classes and all detailed reasons in CSV. The printed columns
# intentionally contain ONLY P, D, or a plain ASCII hyphen.
def label(c):return {'primary':'P','descendant':'D'}.get(c,'-')
inv=read('N10_paper_comparison.csv');pkeys={x['raw_key']:x for x in inv}
formal=[x for x in read('N10_N11_formal.csv') if x['N']=='10']
tracks=read('tracks.csv');modes=read('N12_modes.csv');raw=read('N12_display_source.csv')
mode_tracks={}
for t in tracks:
 if not t['Delta_N12'] or t['any_ambiguous']!='False':continue
 mm=[m for m in modes if all(m[k]==t[k] for k in ['C2','L','P']) and abs(float(m['Delta'])-float(t['Delta_N12']))<1e-9]
 assert len(mm)<=1
 if mm:mode_tracks[mm[0]['phys_id']]=t['track_id']
comparison=[]
for x in raw:
 tid=mode_tracks.get(x['audit_associated_primary_mode']);ref=None
 # Only saved primary trajectories with ordinary/sensitive single raw
 # representatives can transfer a reference tag. Mixed/conflict blocks cannot.
 if x['reviewed_class'] in ['primary','primary_uncertain_window'] and not x['rep'].startswith('C2='):
  cc=[z for z in formal if tid and z['primary_track']==tid and z['phys_level_key'] in pkeys]
  if len(cc)==1:ref=pkeys[cc[0]['phys_level_key']]
 ours=label(x['reviewed_class']);ref_label=(ref['paper_PD'] or '-') if ref else '-'
 highlight=bool(ref and ours!=ref_label and float(x['Delta'])>1e-8)
 comparison.append({**x,'reference_paper_label':ref_label,'our_printed_label':ours,
  'reference_Delta_N10':ref['paper_Delta_printed'] if ref else '',
  'reference_paper_row_id':ref['paper_id'] if ref else '',
  'reference_raw_N10':ref['raw_key'] if ref else '',
  'reference_track':tid if ref else '',
  'reference_match_basis':'saved unambiguous primary trajectory, exact saved mode identity' if ref else 'no accepted direct paper correspondence',
  'comparison_highlight':str(highlight)})
assert len(comparison)==264 and len({x['phys_level_key'] for x in comparison})==264
save('N12_paper_ours_full_precision.csv',comparison)

# Trace exactly the four formerly double-positive raw levels through S1/S2/S3/T7.
old=[x for x in read('old_four_dual.csv') if x['N']=='12'];rr={x['phys_level_key']:x for x in read('run_raw.csv')}
s3={x['phys_level_key']:x for x in read('S3_raw.csv')};t7={x['phys_level_key']:x for x in read('T7_raw.csv')}
conf={x['conflict_id']:x for x in read('run_conflicts.csv')};drops=read('run_dropped.csv');cases=[]
for b in sorted(old,key=lambda x:float(x['Delta'])):
 key=b['phys_level_key'];x=rr[key];z=s3[key];h=t7[key]
 ms=[m for m in read('S3_modes.csv') if m['phys_id']==x['primary_mode_phys_id']]
 assert len(ms)==1;m=ms[0]
 dr=[d for d in drops if all(d[k]==x[k] for k in ['block','L','C2','X','P'])]
 c=conf.get(x['conflict_id'])
 cases.append({'raw_key':key,'rep':x['rep'],'L':x['L'],'P':x['P'],'Delta':x['Delta'],
  'old_wP':b['w_primary'],'old_wD':b['w_descendant'],
  'old_routine_wD_on_current_input':x['w_descendant_v035'],
  'wP_total':x['w_primary'],'wP_clean':x['w_primary_clean'],
  'wD_after_S1':x['w_descendant_S1'],'wD_after_S2':x['w_descendant'],
  'S1_dropped_s2':'|'.join(d['s2_or_residual2'] for d in dr),
  'S1_dropped_loadings':'|'.join(d['loadings'] for d in dr),
  'S2_class':x['cls'],'S2_cos2':c['cos2'] if c else '',
  'S3_raw_class':z['cls_final'],'S3_a':z['S3_a'],'S3_b':z['S3_b'],'S3_c':z['S3_c'],
  'mode_id':m['phys_id'],'mode_barDelta':m['Delta'],'mode_identity':m['mode_identity'],
  'mode_window':m['S3_c'],'mode_kappa_stable_x3':m['stable_kappa_x3'],
  'T7_class':h['revised_class'],'T7_reason':h['revised_reason'],'raw_window':h['window_status'],
  'K2_conflict_direction':c['K2_d'] if c else '',
  'lambda_pred':c['lambda_pred'] if c else '',
  'predicted_parent_Delta':c['parent_Delta'] if c else '',
  'predicted_parent_L':c['parent_L'] if c else '',
  'predicted_level':c['parent_level'] if c else '',
  'our_printed_label':'P' if x['rep']=='14' else '-'})
assert len(cases)==4
save('four_states_S1_S2_S3_T7_audit.csv',cases)
save('four_states_window_raw.csv',[x for x in read('T3_raw.csv') if x['phys_level_key'] in {b['phys_level_key'] for b in old}])
save('four_states_window_modes.csv',[x for x in read('T3_modes.csv') if x['pid'] in {m['pid'] for m in read('S3_modes.csv') if m['phys_id'] in {c['mode_id'] for c in cases}}])
assert all(float(x['wD_after_S1'])<.9 for x in cases)
assert all(x['S2_class']=='ambiguous_primary_descendant_conflict' for x in cases if x['rep']=='35')
cfg=json.loads((A/'current_gate090.json').read_text(encoding='utf8'));assert cfg['raw_class_weight']==.9 and cfg['descendant_span']['option']=='B'

def rep(s):
 if s in ['35p','35prime']:return r'\rep{35}^{\prime}'
 if s.startswith('C2='):return r'C_2='+s.split('=')[1].split('{')[0]
 if s=='91':return r'\rep{91}^{\dagger}'
 return r'\rep{'+s+'}'
def block(groups,head,spec,render,rule,font='8.1'):
 out=[r'\begingroup\fontsize{'+font+r'}{11.5}\selectfont\setlength{\tabcolsep}{0.6pt}\renewcommand{\arraystretch}{1.02}']
 for i,g in enumerate(groups):
  out += [r'\begin{minipage}[t]{0.244\linewidth}\vspace{0pt}\centering',r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+spec+'@{}}',r'\hline\hline',head+r'\\\hline']
  prev=None
  for x in g:
   if prev:
    sep=rule(x,prev)
    if sep:out.append(sep)
   out.append(render(x)+r' \\');prev=x
  out.append(r'\hline\hline\end{tabular*}\end{minipage}'+(r'\hfill%' if i<3 else r'\par'))
 out.append(r'\endgroup')
 return '\n'.join(out)

out=[r'{\small\textbf{TABLE I.} Direct comparison with the published $N=10$ spectrum '
 r'(Ref.~[1], Table VI), $g=0.9437$, $\ell\leq3$, $\Delta<5.5$. '
 r'Ref. and Ours give the published and current P/D assignments at the same size and coupling. '
 r'Every uncertain assignment is printed as a plain hyphen. Bold dimensions mark differing assignments.}\par\vspace{6pt}']
def rend10(x):
 old=x['paper_PD'] or '-';ours=label(x['current_class']);v=x['paper_Delta_printed']
 if old!=ours and float(x['paper_Delta'])>0:v=r'\textbf{'+v+'}'
 return ' & '.join(['$'+x['paper_L']+'$','$'+x['paper_parity']+'$','$'+rep(x['rep'])+'$',v,old,ours])
def rule10(x,p):
 if x['rep']!=p['rep']:return r'\hline'
 if x['paper_PD']=='P' or x['paper_PD']=='' and p['paper_PD']!='':return r'\cline{4-4}'
 return ''
out.append(block([[x for x in inv if x['column_group']==str(i)] for i in range(1,5)],r'$\ell$ & $\mathcal P$ & \SOrephead & $\Delta_{10}$ & Ref. & Ours','cccrcc',rend10,rule10,font='8.4'))
out.append(r'\vspace{6pt}{\footnotesize P: primary; D: descendant; -: no definite assignment in that column. '
 r'For Ours, this includes mixed weights, window sensitivity, incomplete family evidence, and unresolved conflicts. '
 r'Ref. retains the original table labels, including unassigned entries. '
 r'The 129 published row identifiers are matched to full-precision local raw levels at the same $N$ and $g$. '
 r'Short rules retain the reference grouping. $\dagger$ The reference prints $\rep{91}$; local $C_2=20$ alone '
 r'does not distinguish $\rep{91}$ from $\rep{231}$.}\par\vspace{5pt}')
out.append(r'{\footnotesize [1] Z.~Zhou, L.~Hu, W.~Zhu and Y.-C.~He, arXiv:2306.16435v3, Table VI (p.~16).}\par')

for page in [1,2]:
 out.append(r'\clearpage')
 out.append(r'{\small\textbf{TABLE II'+(' (continued)' if page==2 else '')+r'.} Complete retained $N=12$ spectrum '
  r'($g_*(12)=1.0092383$, $\ell\leq3$, $\Delta\leq6.25$; 264 raw levels). '
  r'Ref. gives the published $N=10$ label only where an existing unambiguous trajectory supplies a direct correspondence; '
  r'$\Delta_{10}$ identifies that reference row. Ours is the current $N=12$ assignment.}\par\vspace{6pt}')
 def rend12(x):
  v=f"{float(x['Delta']):.3f}"
  if x['comparison_highlight']=='True':v=r'\textbf{'+v+'}'
  return ' & '.join(['$'+x['L']+'$','$'+('+' if x['P']=='1' else '-')+'$','$'+rep(x['rep'])+'$',x['reference_Delta_N10'] or '-',v,x['reference_paper_label'],x['our_printed_label']])
 def rule12(x,p):
  if x['rep']!=p['rep']:return r'\hline'
  if x['group_key']!=p['group_key']:return r'\cline{4-7}'
  return ''
 out.append(block([[x for x in comparison if int(x['page'])==page and int(x['panel'])==j] for j in range(1,5)],
  r'$\ell$ & $\mathcal P$ & \SOrephead & $\Delta_{10}$ & $\Delta_{12}$ & Ref. & Ours',
  'cccrrcc',rend12,rule12,font='7.8'))
 out.append(r'\vspace{6pt}{\footnotesize All uncertain entries use the same plain hyphen, without subscripts or superscripts. '
  r'In Ref., a hyphen means an unassigned published label or an unavailable verified correspondence; '
  r'a missing $\Delta_{10}$ distinguishes the latter. The source paper contains $N=10$ data, not an $N=12$ table. '
  r'No reference label is inferred from a nearby energy or a missing counterpart. '
  r'Bold $\Delta_{12}$ entries mark differences on verified correspondences. '
  r'Raw records with source P$_r$ labels remain unassigned here; they are not ordinary raw primaries. '
  r'The underlying source classes and exact identity keys are preserved in the accompanying CSV.\par '
  r'The four reference P/D-overlap cases are audited separately. Two $\rep{35}$ modes remain unresolved '
  r'after conflict separation, and the $\rep{10}$ level fails the window qualification; these entries are printed as -. '
  r'The $\rep{14}$ level at $\Delta_{12}=5.303$ retains P after the descendant-span revision and window checks.\par '
  r'$\Delta=2(E-E_0)/(E_J-E_0)$, with $\Delta_J=2$ and $\Delta_{T_{\mu\nu}}=3$ defining $g_*(N)$. '
  r'Counts in Ours: 45 P (including the identity), 154 D, 65 unassigned. '
  r'Long rules separate representations; short rules separate stored family/assignment groups. '
  r'$C_2$ is retained when it does not fix the representation uniquely.}\par')
(R/'tables.tex').write_text('\n'.join(out)+'\n',encoding='utf8')
stats={'N10_reference_rows':129,'N12_full_rows':264,'N12_display':dict(collections.Counter(x['our_printed_label'] for x in comparison)),
 'N12_reference_correspondences':sum(bool(x['reference_paper_row_id']) for x in comparison),
 'plain_hyphen_only':all(x['our_printed_label'] in ['P','D','-'] and x['reference_paper_label'] in ['P','D','-'] for x in comparison),
 'four_cases_traced':4,'method_option':'B (SVD), not greedy comparator','raw_gate':.9,
 'subspace_changed':True,'classification_logic_changed':True,'source_classification_files_modified':False,
 'main_manuscript_and_Overleaf_modified':False}
(R/'QA_data.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
(R/'input_SHA256.json').write_text(json.dumps({str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for folder in [D,A] for p in folder.iterdir() if p.is_file()},indent=2),encoding='utf8')
print(json.dumps(stats,indent=2))
