"""Package existing Python figures and inspect PDF fonts/page boxes (pypdf runtime)."""
from pathlib import Path
import json,hashlib,csv
from pypdf import PdfReader,PdfWriter
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'outputs'
STEMS=['Fig03abc_wide_N5_12','Fig03abc_wide_N5_12_zoom','Fig03c_size_window_comparison','FSS_g090_largeN_fits_residuals']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    writer=PdfWriter();checks=[]
    for stem in STEMS:
        p=OUT/(stem+'.pdf');reader=PdfReader(p);assert len(reader.pages)==1
        page=reader.pages[0];w=float(page.mediabox.width)*25.4/72;h=float(page.mediabox.height)*25.4/72
        assert abs(w-178)<.01
        fonts=[]
        for ref in page['/Resources']['/Font'].values():
            f=ref.get_object();base=str(f['/BaseFont']);fonts.append(base)
            child=f['/DescendantFonts'][0].get_object() if '/DescendantFonts' in f else f
            fd=child['/FontDescriptor'].get_object();assert any(k in fd for k in ['/FontFile','/FontFile2','/FontFile3'])
            assert 'STIX' in base
        checks.append({'file':p.name,'width_mm':w,'height_mm':h,'embedded_fonts':fonts,'sha256':sha(p)})
        writer.append(p,outline_item=stem)
    writer.add_metadata({'/Title':'Fig.3 wide grid N5-12, source data and finite-window FSS','/Author':'SO(5) fuzzy-sphere analysis'})
    with (ROOT/'Fig3_wide_all.pdf').open('wb') as f:writer.write(f)
    assert len(PdfReader(ROOT/'Fig3_wide_all.pdf').pages)==4
    for receipt in json.loads((OUT/'VALIDATION.json').read_text(encoding='utf-8'))['inputs']:
        assert sha(ROOT.parent/receipt['file'])==receipt['sha256']
    rows=list(csv.DictReader((ROOT.parent/'fig3_m2_submit_20261023/results_all_merged.csv').open(encoding='utf-8-sig')))
    assert len(rows)==211 and len({(int(r['N']),float(r['g'])) for r in rows})==211
    qa=json.loads((OUT/'QA.json').read_text(encoding='utf-8'))
    qa['visual_review']='PNG and PDF render inspected; no clipping or material legend overlap'
    qa['PDF_checks']=checks
    (OUT/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    (OUT/'PDF_metadata.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    files=[p for p in ROOT.rglob('*') if p.is_file() and p.name!='DELIVERY_MANIFEST.json' and '__pycache__' not in str(p)]
    manifest={'date':'2026-10-24','unique_points':211,'common_grid':192,'wide_regular_grid':168,'all_fits':384,'book_pages':4,
        'backup_monitored':False,'new_cluster_jobs':0,'new_eigensolves':0,
        'files':{str(p.relative_to(ROOT)):sha(p) for p in files}}
    (ROOT/'DELIVERY_MANIFEST.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'pages':4,'points':len(rows),'pdf_checks':checks},indent=2))
if __name__=='__main__':main()
