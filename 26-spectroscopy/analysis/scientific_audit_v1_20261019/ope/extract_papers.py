"""Read-only local primary-source extraction; outputs remain in audit folder."""
import json
import pdfplumber
from oracle import HERE

paperdir=HERE.parents[1]/'paper_tables_ope_spectrum_audit_20261012/papers'
records=[]
for name in ['2306.16435.pdf','2303.08844.pdf','2310.08343.pdf']:
    with pdfplumber.open(paperdir/name) as pdf:
        for i,pg in enumerate(pdf.pages):
            text=pg.extract_text() or ''
            terms=[k for k in ['(C21)','(C17)','(C4)','(S11)','TABLE III','(C1)','(S17)','b2','(S12)','TABLE I'] if k in text]
            if terms:
                records.append({'paper':name,'page':i+1,'matched_terms':terms,'text':text})
                print(name,i+1,terms)
(HERE/'paper_pages.json').write_text(json.dumps(records,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
