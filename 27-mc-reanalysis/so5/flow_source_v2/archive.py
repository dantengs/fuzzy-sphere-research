"""Package only this independent analysis after completion of the referee report."""
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
import json, re

here=Path(__file__).resolve().parent
def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def files(root):
    return sorted(p for p in root.rglob('*') if p.is_file() and
                  not any(c in ('__pycache__','.git','.venv','venv') for c in p.parts)
                  and not p.is_symlink() and p.suffix not in ('.pyc','.pyo'))

def snapshot():
    return {p.relative_to(here).as_posix():digest(p)
            for d in ('direct','evolution') for p in files(here/d)}

if __name__ == '__main__':
    assert digest(here/'SYNTHESIS_PLAN.md')==json.loads((here/'synthesis_lock.json').read_text())['sha256']
    before=json.loads((here/'sealed_inputs.json').read_text(encoding='utf-8'))['files']
    if snapshot()!=before:
        raise RuntimeError('Analyst files changed after the audit began. Review before release.')
    for name in ('REPORT_ZH.md','source_comparison.csv','source_comparison.json','audit/FIXED_AUDIT_ZH.md','flow_comparison.png'):
        assert (here/name).is_file(),name
    assert digest(here/'audit/FINAL.lock.json')=='dfd4f1670c1462892a2dee38b55bf14d539fea1d46a94f7861d5aecea06e9e2c'
    for lock in ['FINAL','PHASE_II','PHASE_I']:
        for item in json.loads((here/'audit'/(lock+'.lock.json')).read_text(encoding='utf-8-sig'))['files']:
            name=item.get('file') or item['relpath']
            assert digest(here/'audit'/name)==item['sha256'].lower(),name
    for lock in ['RUN','RESULTS']:
        for name,h in json.loads((here/'evolution_fixed'/(lock+'.lock.json')).read_bytes())['hashes'].items():
            assert digest(here/'evolution_fixed'/name)==h,name
    for src in here.glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)', src.read_text(encoding='utf-8')):
            if not link.startswith('https://'):
                assert (here/link).exists(),(src,link)
    entries={p.relative_to(here).as_posix():digest(p) for p in files(here)}
    manifest={'created_utc':datetime.now(timezone.utc).isoformat(),
              'study':'Independent reconstructions and analyses of arXiv:2612.27410v1 Figure 2',
              'source_type':'published vector graphics, no raw MC chains',
              'files':entries}
    target=here.with_suffix('.zip')
    with ZipFile(target,'x',compression=ZIP_DEFLATED) as archive:
        for name in entries:
            archive.write(here/name,arcname=here.name+'/'+name)
        archive.writestr(here.name+'/archive_manifest.json',json.dumps(manifest,indent=2))
    with ZipFile(target) as check:
        assert check.testzip() is None
        for name,key in entries.items():
            assert sha256(check.read(here.name+'/'+name)).hexdigest()==key
    print({'archive':str(target),'files':len(entries)+1,'bytes':target.stat().st_size,
           'sha256':digest(target)})
