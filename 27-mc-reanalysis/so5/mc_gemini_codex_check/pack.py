from pathlib import Path
import hashlib, zipfile, tempfile,sys,subprocess,re
root=Path(__file__).resolve().parent
archive=root/'Gemini_AB_eight_refits.zip'
manifest=root/'SHA256SUMS.txt'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for doc in [root/'README.md',root/'receipts/INDEX.md']:
    for ref in re.findall(r'\]\(([^)]*)\)',doc.read_text(encoding='utf8')):
        assert (doc.parent/ref).exists(),ref
paths=sorted(p for p in root.rglob('*') if p.is_file() and p not in (archive,manifest)
             and '__pycache__' not in p.parts and p.suffix!='.pyc')
entries={p.relative_to(root).as_posix():sha(p) for p in paths}
manifest.write_text(''.join(h+'  '+n+'\n' for n,h in entries.items()),encoding='utf8')
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in paths+[manifest]:
        z.write(p,p.relative_to(root).as_posix())
with tempfile.TemporaryDirectory() as t:
    d=Path(t)
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        z.extractall(d)
    for name in ['verify_receipts.py','audit/check_branch.py','audit/verify_eight.py']:
        subprocess.run([sys.executable,'-B',name],cwd=d,check=True,stdout=subprocess.DEVNULL)
    changed=[n for n,h in entries.items() if sha(d/n)!=h]
    assert not changed,changed
print('Rechecked',len(entries),'files from ZIP. Bytes',archive.stat().st_size,'sha256',sha(archive))

