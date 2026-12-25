"""Package only completed reviews and compact operational records, never raw chain directories."""
from pathlib import Path
import json,sys,tarfile,hashlib,subprocess
d=Path(__file__).resolve().parent
label=sys.argv[1]
assert label.isalnum() and not (d/(label+'.tar.gz')).exists()
status=d/(label+'.json')
subprocess.run([sys.executable,'-B',d/'status.py',status.name],check=True,cwd=d)
jobs=json.loads(status.read_bytes())['jobs']
with tarfile.open(d/(label+'.tar.gz'),'x:gz') as t:
 def add(p):t.add(p,arcname=str(p.relative_to(d)),recursive=False)
 add(status)
 for job,row in jobs.items():
  tag=row['tag'];name=row['group'];f=d/'review'/tag/name
  if row['review']=='VERIFIED':
   for p in f.iterdir():
    if p.is_file():add(p)
  if tag.startswith('wave'):
   base=d/tag/name
   for p in (base/'jobs.json',base/'batch/campaign.json',f/'verify_job.json',f/'source.json'):
    if p.exists():add(p)
   for p in (base/'batch'/name/'audit').glob('*.json'):add(p)
 for p in sorted((d/'estimates').glob('*.json'))+sorted((d/'points').glob('*.json')):add(p)
print(hashlib.sha256((d/(label+'.tar.gz')).read_bytes()).hexdigest(),label)
