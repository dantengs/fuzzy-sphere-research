"""Validate the already reviewed local artifact, without executing any included code."""
import csv
import hashlib
import json
import re
import stat
import subprocess
import tempfile
from pathlib import Path
from statistics import median
from zipfile import ZipFile

base = Path(__file__).resolve().parents[1]
zip_path=base/'Ising_native_20261221.zip'
def check(ok,name):
    if not ok:
        raise ValueError(name)
def read_manifest(src):
    records={}
    for line in src.read_text('ascii').splitlines():
        h,p=line.split('  ',1)
        check(re.fullmatch('[0-9a-f]{64}',h) and p not in records,'checksum format')
        records[p]=h
    return records
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def files_ok(root,manifest):
    for p,h in read_manifest(root/manifest).items():
        check((root/p).is_file() and (root/p).resolve().is_relative_to(root.resolve()),'missing file')
        check(digest(root/p)==h,'content mismatch '+p)

check(read_manifest(zip_path.with_suffix('.zip.sha256'))=={zip_path.name:digest(zip_path)},'ZIP')
files_ok(base,'Ising_speed.sha256')
with ZipFile(zip_path) as z:
    names=z.namelist()
    check(len(set(n.lower() for n in names))==len(names)==112,'duplicate files')
    check(len([n for n in names if n.endswith('.pack')])==2,'unexpected pack count')
    for item in z.infolist():
        p=Path(item.filename)
        check(not p.is_absolute() and not p.drive and '..' not in p.parts and stat.S_ISREG(item.external_attr>>16),'unsafe file')
        check('private' not in p.parts and 'attempts' not in p.parts and p.suffix not in ('.log','.jsonl','.npz','.npy','.outcome','.pkl','.sqlite'),'attempt data')
        if p.name=='ising-standalone' or p.suffix=='.so':
            check((item.external_attr>>16)&0o111 and z.read(item.filename)[:4]==b'\x7fELF','executable')
        if p.suffix!='.pack':
            b=z.read(item.filename)
            if item.filename=='candidate/native/_ising_mc.cpython-39-x86_64-linux-gnu.so':
                # A header assertion records this fixed, public development header.
                # Keep the exact reviewed .so; its whole-file lock is checked below.
                header=b'/nfs/work/researcher/ising_native_20261221/py-devel/usr/include/python3.9/cpython/abstract.h'
                check(b.count(header)==1,'extension header metadata')
                b=b.replace(header,b'')
            check(b'/nfs/work/researcher/' not in b and b'\\Users\\researcher' not in b,'private host path '+p.name)

with tempfile.TemporaryDirectory(prefix="ising_review_",dir=base) as scratch:
    scratch=Path(scratch)
    subprocess.run(['tar.exe','-xf',str(zip_path),'-C',str(scratch)],check=True)
    extracted={p.relative_to(scratch).as_posix() for p in scratch.rglob('*') if p.is_file()}
    check(extracted==set(names)==(set(read_manifest(scratch/'SHA256SUMS'))|{'SHA256SUMS'}),'file set')
    files_ok(scratch,'SHA256SUMS')
    files_ok(scratch/'linux/inputs','inputs.sha256')
    files_ok(scratch/'candidate','../provenance/extension.full.sha256')
    libs=(scratch/'provenance/ising-standalone.ldd').read_text()
    check('libpython' not in libs and 'not found' not in libs,'dependency')
    check(digest(scratch/'linux/ising-standalone')==read_manifest(scratch/'provenance/binary.sha256')['native/standalone/ising-standalone'],'binary')
    for n in ['README_ZH.md','PERFORMANCE_ZH.md']:
        for p in re.findall(r'\]\(([^)]+)\)',(scratch/n).read_text('utf-8')):
            check((scratch/p).exists(),n+' link '+p)
    perf=scratch/'performance'
    report=(scratch/'PERFORMANCE_ZH.md').read_text('utf-8')
    view=(perf/'Ising_speed.html').read_text('utf-8')
    check(digest(perf/'Ising_speed.html')==digest(base/'Ising_speed.html'),'view')
    with (perf/'timing_v2.csv').open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.reader(f))[1:]
    check(len(rows)==8,'direct CSV')
    for i,sector in enumerate(('boundary','vector')):
        expected=('标量','向量')[i]
        orig=json.loads((perf/(sector+'.json')).read_bytes())
        check(orig['sector']==sector and orig['stage']=='pilot' and orig['status']=='ok','metadata')
        ns=orig['timings_ns']
        P,V,S=ns['python'],ns['v1'],ns['standalone']
        for j,(p,v,s) in enumerate(zip(P,V,S,strict=True)):
            row=rows[4*i+j]
            check(row[0]==expected and int(row[1])==j+1 and list(map(int,row[3:6]))==[p,v,s],'CSV round')
            check(all(abs(float(a)-b)<=5.01e-10 for a,b in zip(row[6:],(p/s,v/s,p/v),strict=True)),'CSV ratios')
        for numbers in (P,V,S):
            m,lo,hi=[f'{x*1e-6:.3f}' for x in (median(numbers),min(numbers),max(numbers))]
            check(m in view and f'{m} [{lo}, {hi}]' in report,'median/range')
        for a,b in ((P,S),(V,S),(P,V)):
            ratio=[x/y for x,y in zip(a,b,strict=True)]
            check(min(ratio)>1 and all(f'{x:.2f}' in report for x in (min(ratio),median(ratio),max(ratio))),'paired')
        setup=ns['prepare']+ns['verify_pack']+median(S)
        build=json.loads((perf/'compile.json').read_bytes())['program_ns']
        for val in [setup,setup+build]:
            check(f'{val/1e6:,.3f}' in report and f'{val/1e6:.3f}' in view,'setup')
    print('PASS independent tar extraction, all member hashes and executable flags')
    print('PASS binary identity, input locks, privacy exclusions, links and timing receipt cross-checks')
print(zip_path.name, digest(zip_path))
