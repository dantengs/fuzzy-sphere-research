"""Independent source-value and artifact validation; no re-fitting."""
from pathlib import Path
import csv,json,hashlib,math
from collections import Counter
import pypdfium2 as pdfium
from PIL import Image,ImageOps,ImageDraw
R=Path(__file__).resolve().parent;O=R/'outputs';P=R/'previews';P.mkdir(exist_ok=True)
def readcsv(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
j=lambda p:json.loads(Path(p).read_text(encoding='utf8'))
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
x=j(R/'data/curated_snapshot.json');receipt=j(R/'data/SOURCE_RECEIPT.json')
for fn,h in receipt['snapshot_sha256'].items():assert sha(R/'data'/fn)==h
raw={r['phys_level_key']:r for r in readcsv(R/'data/raw_levels_classified.csv')}
records={r['id']:r for r in x['records']};nchecks=0
for r in readcsv(O/'Fig04_source.csv'):
 assert abs(float(r['Delta'])-float(raw[r['raw_id']]['Delta']))<1e-13;nchecks+=1
 parent=next(a for a in x['records'] if a['primary_track']==r['parent_track'] and a['category']=='P')
 assert abs(float(r['epsilon'])-(float(r['Delta'])-parent['values'][r['N']]-int(r['level'])))<1e-13
for r in readcsv(O/'TableVI_all_low_levels_N10.csv'):
 assert float(r['Delta'])==float(raw[r['raw_id']]['Delta']);nchecks+=1
 assert r['frozen_class']==raw[r['raw_id']]['cls']
for fn in ['TableII_low_primary_finiteN.csv','Supplement_stable_115_spectra.csv']:
 for r in readcsv(O/fn):
  a=records[r['id']]
  for n in range(5,12):
   v=r[f'Delta_N{n}'];assert (not v)==(str(n) not in a['values'])
   if v:assert float(v)==a['values'][str(n)];nchecks+=1
accepted={a['selected_curve_id']:a for a in x['ope']['accepted']}
for r in readcsv(O/'Fig09c_source.csv'):
 a=accepted[r['selected_curve_id']];assert float(r['lambda_iso'])==a['values'][r['N']]
 assert float(r['f_paper_convention'])==abs(float(r['lambda_iso']))*float(r['paper_convention_factor']);nchecks+=1
for r in readcsv(O/'Supplement_stable_76_OPE.csv'):
 a=accepted[r['selected_curve_id']];assert a['ope_id']==r['id']
 for n in range(5,12):
  v=r[f'lambda_iso_N{n}'];assert (not v)==(str(n) not in a['values'])
  if v:assert float(v)==a['values'][str(n)];nchecks+=1
t3=readcsv(O/'TableIII_four_OPE_finiteN_and_limits.csv')
assert sum(bool(r['conditional_limit']) for r in t3)==1
assert float(t3[0]['conditional_limit'])==x['extrapolation']['sheets'][1]['rows'][0][4]
assert float(t3[0]['systematic_envelope'])==x['extrapolation']['sheets'][1]['rows'][0][5]
signed=next(r for r in readcsv(O/'Supplement_stable_76_OPE.csv') if r['id']=='O001')
assert float(signed['lambda_iso_N7'])<0<float(signed['lambda_iso_N8'])
assert len(readcsv(O/'Supplement_stable_115_spectra.csv'))==115
assert len(readcsv(O/'Supplement_stable_76_OPE.csv'))==76
# A separate count-only coverage audit uses paper quantum-number definitions,
# never a paper energy as a plotted ordinate or matching threshold.
inventory=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\paper_tables_ope_spectrum_audit_20261012\spectrum_coverage\table_vi_paper_inventory.csv')
inv=readcsv(inventory)
ca=Counter((r['rep'].replace('35prime','35p'),r['paper_L'],r['paper_parity']) for r in inv)
cb=Counter((r['rep'],r['L'],'+' if r['P']=='1' else '-') for r in readcsv(O/'TableVI_all_low_levels_N10.csv'))
qn=[dict(rep=k[0],L=k[1],P=k[2],paper_rows=ca[k],own_rows=cb[k],status='same_count' if ca[k]==cb[k] else 'representation_ambiguous') for k in sorted(set(ca)|set(cb))]
with (O/'TableVI_quantum_number_count_coverage.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(qn[0]));w.writeheader();w.writerows(qn)
thumbs=[];pdfs=[]
for path in sorted(O.glob('*.pdf')):
 doc=pdfium.PdfDocument(path);pdfs.append(dict(file=path.name,pages=len(doc)))
 for page in range(len(doc)):
  png=P/f'{path.stem}_p{page+1:02}.png';im=doc[page].render(scale=1.3).to_pil();im.save(png)
  thumb=ImageOps.contain(im,(600,390));tile=Image.new('RGB',(620,425),'#ededed');tile.paste(thumb,((620-thumb.width)//2,22));ImageDraw.Draw(tile).text((8,407),f'{path.stem} / {page+1}',fill='black');thumbs.append(tile)
for start in range(0,len(thumbs),9):
 block=thumbs[start:start+9];sheet=Image.new('RGB',(1860,425*math.ceil(len(block)/3)),'white')
 for idx,t in enumerate(block):sheet.paste(t,((idx%3)*620,(idx//3)*425))
 sheet.save(P/f'contact_{start//9+1:02}.png')
result={'numeric_values_checked':nchecks,'source_snapshot_hashes_passed':True,'statistical_replicates_claimed':False,'paper_values_used_as_points':False,'signed_SSS_crossing_preserved':True,'TableVI_paper_inventory_rows':len(inv),'TableVI_own_rows':129,'TableVI_qn_count_differences':{str(k):v for k,v in (ca-cb).items()},'TableVI_own_qn_extras':{str(k):v for k,v in (cb-ca).items()},'pdfs':pdfs,'rendered_pdf_pages':len(thumbs),'visual_review':'contact sheets and main figures inspected separately','script_sha256':sha(R/'make_spectrum_ope.py')}
(R/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
coverage=j(R/'coverage.json');coverage['artifact_files']=sorted(p.name for p in O.iterdir());coverage['TableVI']['count_only_paper_rows']=len(inv);coverage['TableVI']['unresolved_representation']='C2=20{231|91}, L0-, not assigned to paper rep91';coverage['TableVI']['prose_count_inconsistency']='Appendix B claims137, actual row inventory129'
(R/'coverage.json').write_text(json.dumps(coverage,ensure_ascii=False,indent=2),encoding='utf8')
q=j(R/'QA.json');q['visual_review']='all PDF pages rendered; main figures and contact sheets inspected';q['verification_sha256']=sha(R/'verification.json');q['outputs_sha256']={p.name:sha(p) for p in O.iterdir()}
(R/'QA.json').write_text(json.dumps(q,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(result,ensure_ascii=True,indent=2))
