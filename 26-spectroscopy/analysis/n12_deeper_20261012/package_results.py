"""Package the immutable input snapshot and processed outputs; never follow node_modules."""
from pathlib import Path
import hashlib, json, zipfile, xml.etree.ElementTree as ET

base=Path(__file__).resolve().parent
output=base.parents[1]/'outputs/archived-session'
book=output/'N12_Job3285_谱学与OPE.xlsx'
ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with zipfile.ZipFile(book) as z:
    sheets=ET.fromstring(z.read('xl/workbook.xml')).find('x:sheets',ns)
    assert len(sheets)==10
    errors=[]; formula_count=0
    for p in z.namelist():
        if p.startswith('xl/worksheets/sheet') and p.endswith('.xml'):
            root=ET.fromstring(z.read(p))
            formula_count+=len(root.findall('.//x:f',ns))
            errors.extend((p,c.attrib['r']) for c in root.findall('.//x:c',ns) if c.attrib.get('t')=='e')
    assert not errors,errors
    assert z.testzip() is None
inputs=[p for folder in ('source','tables') for p in (base/folder).rglob('*') if p.is_file()]
inputs += [base/name for name in ['REPORT.md','summary.json','analyze.py','build_workbook.mjs','workbook_validation.json','package_results.py']]
bundle=output/'N12_Job3285_完整数据与报告.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(inputs):z.write(p,p.relative_to(base).as_posix())
    z.write(book,'N12_Job3285_谱学与OPE.xlsx')
with zipfile.ZipFile(bundle) as z:assert z.testzip() is None
files={str(p):dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [book,bundle,base/'REPORT.md']}
receipt=dict(status='passed',XLSX_sheets=10,XLSX_formula_count=formula_count,XLSX_error_cells=0,packaged_source_and_analysis_files=len(inputs),files=files)
(base/'delivery_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
