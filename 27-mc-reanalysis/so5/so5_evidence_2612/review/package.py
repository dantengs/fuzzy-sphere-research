from pathlib import Path
import sys,hashlib,zipfile,subprocess,datetime
here=Path(__file__).resolve().parents[1]
out=here.parent
digest=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
source=sorted(here.glob('*.tex'))+sorted((here/'figures').glob('*.pdf'))
assert len(source)==13
full=source+[here/n for n in ('verify.py','graphics.py','diagnostics.py','report.pdf','README.md')]+sorted(d for sub in ('table6','reproduction') for d in (here/sub).iterdir() if d.is_file())
for file in (here/'reproduction').glob('*.zip'):
    with zipfile.ZipFile(file) as z:
        assert z.testzip() is None
for group in ('source','full'):
    files=source if group=='source' else full
    dest=out/('so5_evidence_2612'+('_source' if group=='source' else '')+'.zip')
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        manifest=''
        for file in files:
            key=file.relative_to(here).as_posix()
            z.write(file,key)
            manifest+=digest(file)+'  '+key+'\n'
        z.writestr('SHA256SUMS',manifest.encode('utf8'))
    folder=here/'review'/('extract_'+group+'_'+datetime.datetime.now().strftime('%H%M%S%f'))
    folder.mkdir()
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None
        z.extractall(folder)
    for line in (folder/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        h,n=line.split('  ',1)
        assert digest(folder/n)==h
    print(group,len(files),dest.stat().st_size,digest(dest),flush=True)
    def execute(cmd):
        result=subprocess.run(cmd,cwd=folder,stderr=subprocess.STDOUT,stdout=subprocess.PIPE)
        with (folder/'run.log').open('ab') as o:o.write(result.stdout)
        assert result.returncode==0, result.stdout[-900:]
    if group=='full':
        for name in ('verify.py','diagnostics.py','table6/fit_table6.py','table6/rounding.py','graphics.py'):
            execute([sys.executable,'-B',name])
        for n in ['reproduction/'+v+'.csv' for v in ('eq5','eq6','continuous_used','projection')]+['table6/fits.csv']:
            assert (folder/n).read_text(encoding='utf8')==(here/n).read_text(encoding='utf8'),n
        print('5 scripts OK, 5 CSVs identical')
    for _ in range(2): execute(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','report.tex'])
    log=(folder/'report.log').read_text(encoding='utf8',errors='replace')
    assert '19 pages' in log
    assert not any(w in log for w in ('Overfull','Underfull','Warning','Missing character'))
    for pdf in [here/'report.pdf',folder/'report.pdf']:
        s=subprocess.check_output(['pdftotext','-layout',str(pdf),'-'])
        if pdf.parent==here:orig=s
        else:assert s==orig
    print('19 pages clean and text identical',flush=True)
