"""Package portable files only. Verify hashes, relative links and saved numbers after extraction."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from tempfile import TemporaryDirectory
import hashlib,subprocess,sys
root=Path(__file__).resolve().parent
dst=root/'Gemini_MC_panel_review.zip'
manifest=root/'SHA256SUMS.txt'
def summ(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def files():
    for p in sorted(root.rglob('*')):
        r=p.relative_to(root)
        if not p.is_file() or p in (dst,manifest) or 'libs' in r.parts or 'fit_jobs' in r.parts or '__pycache__' in r.parts or r.parts[0].startswith('.'):continue
        assert p.suffix in ('.md','.py','.txt','.log','.json','.csv','.pdf','.tex'),r
        yield p
entries=list(files())
if dst.exists():raise FileExistsError(dst)
manifest.write_text(''.join(f'{summ(p)}  {p.relative_to(root).as_posix()}\n' for p in entries),encoding='utf8')
with ZipFile(dst,'x',compression=ZIP_DEFLATED,compresslevel=7) as z:
    for p in entries+[manifest]:z.write(p,p.relative_to(root).as_posix())
with TemporaryDirectory() as t:
    with ZipFile(dst,'r') as z:
        assert z.testzip() is None
        assert len(z.namelist())==len(entries)+1
        z.extractall(t)
    tmp=Path(t)
    for p in entries+[manifest]:assert summ(tmp/p.relative_to(root))==summ(p)
    for scr in ['verify_bundle.py','make_record.py','audit/verify_vectors.py','cross_check.py']:
        a=subprocess.run([sys.executable,'-B',scr],cwd=tmp,capture_output=True)
        if a.returncode:raise RuntimeError(a.stderr.decode('utf8','replace')[-1000:])
    for name in ['audit/AB_extracted.csv','audit/panel_pairs.csv','audit/vector_check.csv','audit/same_observable.csv']:
        assert summ(tmp/name)==summ(root/name)
    print(len(entries)+1,'files. ZIP CRCs, extracted hashes, sessions, links, scripts and extracted measurements verified.')
print(dst,dst.stat().st_size,summ(dst))

