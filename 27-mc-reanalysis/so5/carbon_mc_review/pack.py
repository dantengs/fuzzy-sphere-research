from pathlib import Path
import hashlib,zipfile,json
base=Path(__file__).resolve().parent
out=base.parent
g=out/'gemini_carbon_fuzzy_mc'
files=[f for f in base.glob('*') if f.is_file() and f.suffix not in ['.pdf','.html']]
files+= [f for folder in ('reference','tasks','panel_check') for f in (base/folder).glob('*') if f.is_file()]
files+= [f for f in g.rglob('*') if f.is_file() and '__pycache__' not in f.parts]
dest=out/'Gemini_Carbon_fuzzy_MC_review.zip'
manifest={}
with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(files):
        n=f.relative_to(out).as_posix()
        z.write(f,n)
        manifest[n]=hashlib.sha256(f.read_bytes()).hexdigest()
    z.writestr('manifest.json',json.dumps(manifest,indent=2))
with zipfile.ZipFile(dest) as z:
    assert z.testzip() is None
    for k,d in manifest.items():assert hashlib.sha256(z.read(k)).hexdigest()==d
print(len(manifest),dest.name,dest.stat().st_size)

