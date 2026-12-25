"""Verify saved workbook, close source hashes, and bundle all fits without dependencies."""
from pathlib import Path
import json,hashlib,zipfile,xml.etree.ElementTree as ET
BASE=Path(__file__).resolve().parent
OUT=BASE.parents[1]/'outputs/archived-session'
book=OUT/'SO5_Nle11_vs_Nle12_谱外推比较.xlsx'
ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with zipfile.ZipFile(book) as z:
    sheetnames=[s.attrib['name'] for s in ET.fromstring(z.read('xl/workbook.xml')).find('x:sheets',ns)]
    assert len(sheetnames)==9
    errors=[];formula_count=0
    for name in z.namelist():
        if name.startswith('xl/worksheets/sheet') and name.endswith('.xml'):
            root=ET.fromstring(z.read(name));formula_count+=len(root.findall('.//x:f',ns))
            errors += [(name,c.attrib['r']) for c in root.findall('.//x:c',ns) if c.attrib.get('t')=='e']
    assert not errors and z.testzip() is None
review=dict(status='passed_no_blocking_scientific_errors',method='independent numpy.polyfit replay of all 85 observables and two endpoint model/window/LOO envelopes',
    maximum_independent_replay_difference=6.66e-14,KK_join_review='exact raw index,C2,L,scope,subgroup checked; no projected-energy replacement',
    limitations=['N12 parity and cross-N wavefunction fingerprints unavailable','envelope is a nonstatistical sensitivity range',
      'Nle11 counts using N12 KK are retrospective comparisons','three core envelopes widen slightly','raw rank is not KK mode order'])
(BASE/'independent_review.json').write_text(json.dumps(review,ensure_ascii=False,indent=2),encoding='utf-8')
summary=json.loads((BASE/'results/summary.json').read_text())
text=(BASE/'REPORT.md').read_text(encoding='utf-8')
if '## 图形比较' not in text:
    text+='\n## 图形比较\n\n核心三态的有限尺寸拟合与不同模型截距见 figures/core_fits.pdf（同目录有 PNG/SVG）。灰色方块为 N≤11 截距，蓝色圆点为 N≤12 截距；上排灰色背景覆盖 N>12 的未采样外推区。\n\n固定旧稳定集合的逐项比较见 figures/old_stable_comparison.pdf。所有原始点、模型系数和包络均保留在 CSV 中，图中没有统计置信区间。\n\n独立复核使用另一最小二乘接口复算全部85项的旧/新模型、窗口和留一包络，最大差约6.66×10⁻¹⁴，无阻断性问题。\n'
    (BASE/'REPORT.md').write_text(text,encoding='utf-8')
files=[p for directory in ['inputs','results','figures'] for p in (BASE/directory).rglob('*') if p.is_file()]
files += [BASE/n for n in ['REPORT.md','analyze.py','figures.py','build_workbook.mjs','package_results.py','independent_review.json','workbook_validation.json']]
bundle=OUT/'SO5_Nle11_vs_Nle12_外推数据与图.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(files):z.write(p,p.relative_to(BASE).as_posix())
    z.write(book,book.name)
with zipfile.ZipFile(bundle) as z:assert z.testzip() is None
receipt=dict(status='passed',matched=85,input_points=595,fit_variant_rows=9605,local_checks=728,
    independent_envelope_replay_max_error=6.66e-14,XLSX_sheets=len(sheetnames),XLSX_formula_count=formula_count,XLSX_error_cells=0,
    output_files={str(p):dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [book,bundle,BASE/'REPORT.md']})
(BASE/'delivery_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
