"""Hash each finished submission before cross-comparison. No edits to submissions."""
from pathlib import Path
from hashlib import sha256
import json
root=Path(__file__).resolve().parents[1]

def files(directory):
    return sorted(p for p in directory.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ('.pyc','.tmp'))

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def seal():
    original=json.loads((root/'source_hashes.json').read_text())
    contents={}
    for i in 'AB':
        for filename in ['REPORT.md','points.csv','fits.csv','PLAN.md','METHOD.md']:
            assert (root/i/filename).is_file(),filename
        for filename,h in original.items():
            assert digest(root/i/'sources'/filename)==h
        for p in files(root/i):
            contents[p.relative_to(root).as_posix()]=digest(p)
    manifest=root/'audit'/'submissions.json'
    if manifest.exists():
        assert contents==json.loads(manifest.read_text()),'Submission changed after freeze'
    else:
        manifest.write_text(json.dumps(contents,indent=2)+'\n',encoding='utf8')
    print(len(contents),'files checked',digest(manifest))
if __name__=='__main__':seal()

