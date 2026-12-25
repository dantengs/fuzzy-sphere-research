from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import csv,re,tempfile,sys,subprocess
from verify import verify,sha,here
def main():
    verify()
    for filename in ['README.md','inputs/A/peer/answer.md','inputs/B/peer/answer.md']:
        for link in re.findall(r'\]\(([^)]+)\)',(here/filename).read_text(encoding='utf8')):
            if '://' not in link:assert ((here/filename).parent/link).is_file(),link
    a=list(csv.DictReader((here/'checks/B_joint.csv').open(encoding='utf8')))
    b=list(csv.DictReader((here/'checks/B_joint_retry.csv').open(encoding='utf8')))
    allrows={x['job']:x for x in a}
    assert len(a)==16 and len(b)==4
    assert all(x['correct_chi2']==allrows[x['job']]['correct_chi2'] for x in b)
    allrows.update({x['job']:x for x in b})
    assert all(x['best_converged']=='True' and float(x['max_penalty'])==0 for x in allrows.values())
    dest=here/'Gemini_AB_cross_review.zip'
    manifest=here/'SHA256SUMS.txt'
    files=[p for p in sorted(here.rglob('*')) if p.is_file() and p not in [manifest,dest] and '__pycache__' not in p.parts]
    manifest.write_text(''.join(sha(f)+'  '+f.relative_to(here).as_posix()+'\n' for f in files),encoding='utf8')
    with ZipFile(dest,'x',compression=ZIP_DEFLATED) as z:
        for f in files+[manifest]:z.write(f,f.relative_to(here).as_posix())
    with tempfile.TemporaryDirectory() as tmp:
        with ZipFile(dest) as z:
            assert z.testzip() is None
            z.extractall(tmp)
        for f in files+[manifest]:assert sha(f)==sha(Path(tmp)/f.relative_to(here))
        subprocess.run([sys.executable,'-B','verify.py'],cwd=tmp,check=True)
        subprocess.run([sys.executable,'-B','verify_cubic.py'],cwd=tmp,check=True,stdout=subprocess.DEVNULL)
        for rel in ['checks/A_cubic.csv','checks/AB_data.csv','checks/B_submitted.csv']:
            assert sha(Path(tmp)/rel)==sha(here/rel)
    print(len(files)+1,'files verified',dest.stat().st_size,sha(dest))
if __name__=='__main__':main()

