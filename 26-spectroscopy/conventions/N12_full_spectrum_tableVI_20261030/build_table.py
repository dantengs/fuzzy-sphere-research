from pathlib import Path
import csv,json,shutil,hashlib,collections,math

R=Path(__file__).resolve().parent;D=R/'data';D.mkdir(exist_ok=True)
sources={
 'N12_all_raw_spectrum_evidence.csv':'manuscript_merge_20261030/data/N12_all_raw_spectrum_evidence.csv',
 'N12_family_grouped_full_spectrum.csv':'manuscript_merge_20261030/data/N12_family_grouped_full_spectrum.csv',
 'N12_Pr_resolution_details.csv':'manuscript_merge_20261030/data/N12_Pr_resolution_details.csv',
 'N12_all_projected_modes_evidence.csv':'manuscript_merge_20261030/data/N12_all_projected_modes_evidence.csv',
 'N12_reference_gate090.csv':'tableVI_N11_N12_conflict_checked_20261025/N12_gate090_full_window.csv',
 'new_primary_comparison.csv':'primary_comparison_tables_20261030/data/new_primary_comparison_full_precision.csv'}
for name,p in sources.items():
 if not (D/name).exists():shutil.copy2(R.parent/p,D/name)
def read(n):
 with (D/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(n,rr):
 keys=list(dict.fromkeys(k for x in rr for k in x))
 with (D/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rr)
raw=read('N12_all_raw_spectrum_evidence.csv');old={x['phys_level_key']:x for x in read('N12_reference_gate090.csv')}
fam={x['raw_key']:x for x in read('N12_family_grouped_full_spectrum.csv')}
new={x['raw_key_N12']:x for x in read('new_primary_comparison.csv') if x['raw_key_N12']}
assert len(raw)==264 and len(fam)==264 and len(new)==12
display={'primary':('P','primary'), 'descendant':('D','descendant'),
 'mixed_primary_descendant':('m','unassigned_mixed'),
 'primary_uncertain_window':('w','unassigned_window'),
 'descendant_uncertain_window':('w','unassigned_window'),
 'nonprimary_no_family_coverage':('u','unassigned_family_coverage'),
 'nonprimary_partial_family_coverage':('u','unassigned_family_coverage'),
 'primary_resolved':('r','source_resolved_record')}
rows=[]
for x in raw:
 key=x['phys_level_key'];b=old[key];fg=fam[key]
 assert x['L']==b['L'] and x['P']==b['P'] and x['C2']==b['C2'] and abs(float(x['Delta'])-float(b['Delta']))<1e-9
 ppass=x['guarded']=='True' and float(x['w_primary'])>=.9
 dpass=float(x['w_descendant'])>=.9
 oldboth=b['primary_pass_any_copy']=='True' and b['descendant_pass_any_copy']=='True'
 code,kind=display[x['reviewed_class']]
 if ppass and dpass:code,kind='C','current_dual_positive'
 if code=='m':assert float(x['w_primary'])<.9 and float(x['w_descendant'])<.9
 z={**x,'display_code':code,'display_meaning':kind,'group_key':fg['group_key'],
    'group_basis':fg['group_basis'],'reference_N12_class':b['cls'],
    'reference_N12_wP':b['w_primary'],'reference_N12_wD':b['w_descendant'],
    'current_dual_positive':str(ppass and dpass),
    'reference_dual_positive':str(oldboth),
    'revised_vs_reference_N12':str(x['reviewed_class']!=b['cls']),
    'additional_primary_vs_paper':str(key in new),
    'paper_reference_Delta_N10':new[key]['Delta'] if key in new else '',
    'paper_reference_label':new[key]['paper_class'] if key in new else ''}
 rows.append(z)
assert sum(x['current_dual_positive']=='True' for x in rows)==0
assert sum(x['reference_dual_positive']=='True' for x in rows)==4
assert sum(x['revised_vs_reference_N12']=='True' for x in rows)==36

# Use the current manuscript's stored family association, never an energy-nearest
# parent assignment. An unassigned block is ordered last in its representation.
reporder=['1','5','10','14','30','35','35p','55','81','105','C2=15{84|154}','C2=20{231|91}']
ordered=[]
for rep in reporder:
 rr=[x for x in rows if x['rep']==rep];groups=collections.defaultdict(list)
 for x in rr:groups[x['group_key']].append(x)
 def grouporder(k):
  gg=groups[k];return (k.startswith('other:'),min(float(x['Delta']) for x in gg))
 for key in sorted(groups,key=grouporder):
  gg=sorted(groups[key],key=lambda x:(x['reviewed_class'] not in ['primary','primary_resolved'],float(x['Delta']),int(x['L']),int(x['P'])))
  ordered.extend(gg)
assert len(ordered)==264 and len({x['phys_level_key'] for x in ordered})==264
for i,x in enumerate(ordered):x.update(page=i//132+1,panel=(i%132)//33+1,row_in_panel=i%33+1)
save('N12_complete_display_ledger.csv',ordered)
save('N12_revision_highlights.csv',[x for x in ordered if x['revised_vs_reference_N12']=='True'])
save('N12_additional_primary_highlights.csv',[x for x in ordered if x['additional_primary_vs_paper']=='True'])
save('N12_dual_positive_reference_and_current.csv',[x for x in ordered if x['reference_dual_positive']=='True' or x['current_dual_positive']=='True'])

def reptex(s):
 if s=='35p':return r'\rep{35}^{\prime}'
 if s.startswith('C2='):return r'C_2='+s.split('=')[1].split('{')[0]
 return r'\rep{'+s+'}'
def status(x):
 code=x['display_code']
 val=(r'\mathrm{'+code+'}') if code in ['P','D'] else (r'\mathrm{P/D}' if code=='C' else r'\text{--}_{\rm '+code+'}')
 flags=[]
 if x['additional_primary_vs_paper']=='True':flags.append(r'\star')
 if x['revised_vs_reference_N12']=='True':flags.append(r'\triangle')
 if x['reference_dual_positive']=='True':flags.append(r'\dagger')
 if flags:val+='^{'+''.join(flags)+'}'
 return '$'+val+'$'

commonlegend=(r'P: accepted primary; D: accepted descendant. $\text{--}_{m}$ replaces the algorithmic MIX label: '
 r'both retained squared projection weights satisfy $w_P<0.90$ and $w_D<0.90$, so no unique P/D assignment is made. '
 r'$\text{--}_{w}$: window-sensitive decision; $\text{--}_{u}$: incomplete parent-family evidence. '
 r'$\text{--}_{r}$ retains a source P$_r$ record separately, without promoting its associated raw level to an ordinary primary. ')
marks=(r'$\star$: an accepted $N=12$ continuation of an additional primary identified relative to Ref.~[1]. '
 r'$\triangle$: the decision or its qualification differs from the matched $N=12$, gate-0.90 reference classification. '
 r'Bold dimensions highlight $\star$ or $\triangle$ entries. '
 r'$\dagger$: both P and D tests passed in that reference; the symbol is a diagnostic flag, not a present P/D assignment. ')
out=[]
for page in [1,2]:
 if page==2:out.append(r'\clearpage')
 out.append(r'{\small\textbf{TABLE IV'+(' (continued)' if page==2 else '')+r'.} Complete retained $N=12$ raw spectrum at '
  r'$g_*(12)=1.0092383$, $\ell\leq3$ and $\Delta\leq6.25$ (264 levels). '
  r'Read the four groups top to bottom and left to right, then continue to the next page. '
  r'The final column gives the assignment and comparison flags.}\par\vspace{6pt}')
 out.append(r'\begingroup\fontsize{8.6}{11.5}\selectfont\setlength{\tabcolsep}{0.8pt}\renewcommand{\arraystretch}{1.02}')
 for panel in range(1,5):
  gg=[x for x in ordered if x['page']==page and x['panel']==panel]
  out.extend([r'\begin{minipage}[t]{0.244\linewidth}\vspace{0pt}\centering',
   r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}cccrc@{}}',r'\hline\hline',
   r'$\ell$ & $\mathcal P$ & \SOrephead & $\Delta$ & class\\\hline'])
  prev=None
  for x in gg:
   if prev:
    if x['rep']!=prev['rep']:out.append(r'\hline')
    elif x['group_key']!=prev['group_key']:out.append(r'\cline{4-5}')
   delta=f"{float(x['Delta']):.3f}"
   if x['additional_primary_vs_paper']=='True' or x['revised_vs_reference_N12']=='True':delta=r'\textbf{'+delta+'}'
   out.append(' & '.join(['$'+x['L']+'$','$'+('+' if x['P']=='1' else '-')+'$','$'+reptex(x['rep'])+'$',delta,status(x)])+r' \\')
   prev=x
  out.append(r'\hline\hline\end{tabular*}\end{minipage}'+(r'\hfill%' if panel<4 else r'\par'))
 out.append(r'\endgroup\vspace{6pt}')
 out.append(r'{\footnotesize '+commonlegend+marks+r'\par '
   r'Long rules separate representations. Short rules separate stored family/assignment groups; '
   r'rows without a secure family are retained in unassigned groups. '
   r'$\Delta=2(E-E_0)/(E_J-E_0)$ with $\Delta_J=2$; $\Delta_{T_{\mu\nu}}=3$ fixes $g_*(12)$. '
   r'$C_2=15$ or $20$ is shown where the Casimir does not fix a unique representation.}\par')
 if page==1:
  out.append(r'\vspace{5pt}{\footnotesize Counts: 45 P (including the identity), 154 D, '
   r'42 $\text{--}_m$, 9 $\text{--}_w$, 10 $\text{--}_u$, and 4 $\text{--}_r$. '
   r'Twelve $\star$ entries are highlighted; 36 records carry $\triangle$. '
   r'No level passes both current P/D tests at weight gate 0.90. '
   r'The four recorded reference dual passes are listed on the next page.\par '
   r'[1] Z.~Zhou, L.~Hu, W.~Zhu and Y.-C.~He, arXiv:2306.16435v3, Table VI. '
   r'The matched $N=12$ reference is the archived gate-0.90 classification; the main table uses the current reviewed catalogue.}\par')
 else:
  out.append(r'\vspace{8pt}{\footnotesize\textbf{Recorded double-positive P/D tests and current review.} '
   r'The two weight pairs below belong to their respective classification versions; they are not combined into one test.}\par\vspace{3pt}')
  out.append(r'\begin{center}\footnotesize\setlength{\tabcolsep}{5pt}\begin{tabular}{ccrrrrrrc}\toprule '
   r'\SOrephead & $\ell^{\mathcal P}$ & $\Delta$ & $w_P^{\rm ref}$ & $w_D^{\rm ref}$ & $w_P^{\rm cur}$ & $w_D^{\rm cur}$ & ref. & current\\\midrule')
  dual=sorted([x for x in ordered if x['reference_dual_positive']=='True'],key=lambda x:float(x['Delta']))
  for x in dual:
   out.append(' & '.join(['$'+reptex(x['rep'])+'$','$'+x['L']+'^{'+('+' if x['P']=='1' else '-')+'}$',
    f"{float(x['Delta']):.3f}",*[f'{float(x[k]):.3f}' for k in ['reference_N12_wP','reference_N12_wD','w_primary','w_descendant']],r'P/D',status(x)])+r' \\')
  out.append(r'\bottomrule\end{tabular}\end{center}\vspace{-5pt}')
  out.append(r'{\footnotesize The two $\rep5$, $\ell=2^-$ source P$_r$ rows at 5.379 and 5.449 '
   r'share one projected mode ($\bar\Delta=5.415$), and are not counted as two independent primaries. '
   r'The $\rep{35}$ source P$_r$ rows at 6.010 and 6.196 have unresolved, window-sensitive projected-mode identities. '
   r'These four raw records therefore appear as $\text{--}_r$. '
   r'Squared primary and descendant projections use finite-window subspaces and need not be complementary; '
   r'MIX and double-positive tests have different meanings.}\par')
(R/'table_N12_complete.tex').write_text('\n'.join(out)+'\n',encoding='utf8')
summary={'raw_rows':len(rows),'pages':2,'panels_per_page':4,'rows_per_panel':33,
 'display_counts':dict(collections.Counter(x['display_code'] for x in rows)),
 'source_class_counts':dict(collections.Counter(x['reviewed_class'] for x in rows)),
 'additional_primary_stars':12,'review_changes_triangles':36,'reference_double_positive_daggers':4,
 'current_double_positive':0,'MIX_display':'dash_m','source_Pr_display':'dash_r; original class preserved in CSV',
 'manuscript_or_Overleaf_modified':False,'new_scientific_calculation':False}
(R/'QA_data.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
(R/'data_SHA256.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in D.glob('*.csv')},indent=2),encoding='utf8')
print(json.dumps(summary,indent=2))
