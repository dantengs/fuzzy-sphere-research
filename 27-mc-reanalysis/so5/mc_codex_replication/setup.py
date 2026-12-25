"""Copy only the two arXiv sources and figures, verifying original checksums before use."""
import json,hashlib,zipfile
from pathlib import Path
base=Path(__file__).resolve().parent
archive=base.parent/'mc_gemini_refit'/'Gemini_AB_refit.zip'
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='92b9ca7d07e348ad443c0f18b37b29f345fa31bce63198d9efe743b06439d953'
entries={}
with zipfile.ZipFile(archive) as z:
    for i in ['A','B']:
        src=base/i/'sources'
        src.mkdir(parents=True,exist_ok=False)
        for name in ['fig2.pdf','figs1.pdf','main.tex','2612.27410v1.pdf','2612.27410v1.txt','2611.20214v1.pdf','2611.20214v1.txt']:
            raw=z.read('B/'+name)
            if 'A/'+name in z.namelist():assert z.read('A/'+name)==raw
            entries[name]=hashlib.sha256(raw).hexdigest()
            (src/name).write_bytes(raw)
(base/'source_hashes.json').write_text(json.dumps(entries,indent=2),encoding='utf8')

