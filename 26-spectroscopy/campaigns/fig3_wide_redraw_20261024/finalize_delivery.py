"""Verify standalone reproduction, then hash and zip the adopted Fig.3 package."""
from pathlib import Path
import csv,json,hashlib,zipfile
from PIL import Image,ImageChops
ROOT=Path(__file__).resolve().parent
ATLAS=ROOT.parent/'paper2306_all_figures_20261023'
DEST=ATLAS/'Fig03_final'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def main():
    reproduced=ROOT/'reproduction_check'
    a=Image.open(DEST/'Fig03.png').convert('RGBA');b=Image.open(reproduced/'Fig03.png').convert('RGBA')
    assert a.size==b.size and all(v==(0,0) for v in ImageChops.difference(a,b).getextrema())
    assert read(DEST/'data/FSS_all_windows.csv')==read(reproduced/'FSS_all_windows.csv')
    assert len(read(DEST/'data/source_data_211_points.csv'))==211
    assert len(read(DEST/'data/Fig03_panel_c.csv'))==48
    for ext in ['pdf','svg','png']:
        assert sha(DEST/('Fig03.'+ext))==sha(ROOT/'outputs'/('Fig03abc_wide_N5_12.'+ext))
    p=DEST/'PROVENANCE.json';r=json.loads(p.read_text(encoding='utf-8'))
    r['reproduction_validation']={'PNG_pixel_identical':True,'dimensions':a.size,'all_384_fit_rows_identical':True,
        'source_rows':211,'panel_c_rows':48,'adopted_files_byte_identical_to_selected_version':True}
    r['pdf_metadata']=json.loads((ROOT/'outputs/PDF_metadata.json').read_text(encoding='utf-8'))[0]
    p.write_text(json.dumps(r,ensure_ascii=False,indent=2),encoding='utf-8')
    entries=sorted(p for p in DEST.rglob('*') if p.is_file() and p.name!='SHA256SUMS')
    (DEST/'SHA256SUMS').write_text(''.join(sha(p)+'  '+p.relative_to(DEST).as_posix()+'\n' for p in entries),encoding='utf-8')
    archive=ATLAS/'Fig03_final_20261024.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DEST.rglob('*')):
            if p.is_file():z.write(p,arcname='Fig03_final/'+p.relative_to(DEST).as_posix())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    archive.with_suffix('.zip.sha256').write_text(sha(archive)+'  '+archive.name+'\n',encoding='utf-8')
    print(json.dumps({'package':str(DEST),'zip':str(archive),'files':len(entries)+1,'zip_sha256':sha(archive),
        'reproduction':'PASS: pixel-identical PNG and all fit rows'},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
