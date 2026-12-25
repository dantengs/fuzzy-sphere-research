from pathlib import Path
import re,hashlib,sys,zipfile,subprocess,tempfile
root=Path(__file__).resolve().parent
def h(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def main():
    for md in ['README.md','RUN.md','PROMPTS.md']:
        for href in re.findall(r'\]\(([^)]+)\)',(root/md).read_text(encoding='utf8')):
            if '://' not in href:assert (root/href).is_file(),href
    dest=root/'Gemini_AB_refit.zip'
    manifest=root/'SHA256SUMS.txt'
    items=[f for f in sorted(root.rglob('*')) if f.is_file() and f not in (manifest,dest) and not set(f.parts).intersection({'jobs_v2','__pycache__'})]
    manifest.write_text(''.join(h(f)+'  '+f.relative_to(root).as_posix()+'\n' for f in items),encoding='utf8')
    with zipfile.ZipFile(dest,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for f in items+[manifest]:z.write(f,f.relative_to(root).as_posix())
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile(dest) as z:
            assert z.testzip() is None
            z.extractall(tmp)
        for f in items+[manifest]:assert h(f)==h(Path(tmp)/f.relative_to(root))
        subprocess.run([sys.executable,'-B','verify_outputs.py'],cwd=tmp,check=True)
        for name in ['matched_data.csv','model_results.csv','PROMPTS.md']:assert h(Path(tmp)/name)==h(root/name)
    print('Verified',len(items)+1,'files',dest.stat().st_size,h(dest))
if __name__=='__main__':main()

