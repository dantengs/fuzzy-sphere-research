import re,csv,json
from pathlib import Path
O=Path(__file__).parent
text=(O/'2306.16435.txt').read_text(encoding='utf8')
p16=text.split('PAGE 16\n',1)[1].split('PAGE 17\n',1)[0]
# Parse numeric columns directly from the PDF extraction, independent of existing inventory.
rows=[]
for line in p16.splitlines():
    m=re.fullmatch(r'([0-3])\s+([+−-])\s+(1|5|10|14|35|35′|30|81|55|91)\s+(\d\.\d{3})(?:\s+([PD]))?',line.strip())
    if m: rows.append(dict(L=m[1],parity=m[2].replace('−','-'),rep=m[3],Delta=m[4],PD=m[5] or '',pdf_page=16))
with (O/'tableVI_independent_pdf_inventory.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
release=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\Nle10_stable_release_20261019\results\kk_update_20261019')
old=list(csv.DictReader((release/'spectrum/paper_identity_audit.csv').open(encoding='utf-8-sig')))
# Ordered columns are confirmed against the supplied page image.
errors=[]
for i,(a,b) in enumerate(zip(rows,old)):
    for k,v in [('L','paper_L'),('parity','paper_parity'),('rep','paper_rep_printed'),('Delta','paper_Delta_printed'),('PD','paper_PD')]:
        if a[k]!=b[v].replace('−','-'):errors.append(dict(index=i+1,field=k,pdf=a[k],inventory=b[v]))
out=dict(pdf_rows=len(rows),inventory_rows=len(old),mismatch_count=len(errors),errors=errors,counts_PD={v:sum(r['PD']==v for r in rows) for v in ('P','D','')})
(O/'tableVI_independent_comparison.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(out,ensure_ascii=False,indent=2))
for page in text.split('PAGE ')[1:]:
    number=page.split('\n',1)[0]
    for phrase in ['Parameter𝑉/𝑈 is taken','We also need to stress that these values','ΔT = 3 holds','We try to fit','slowly walks']:
        if phrase in page:print('ANCHOR',number,phrase)

