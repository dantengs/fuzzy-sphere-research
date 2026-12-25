"""Package only this task's source and small receipts; exclude local wavefunctions."""
import hashlib,tarfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
suffixes={'.jl','.py','.sh','.sbatch','.json','.toml','.txt','.md','.log','.sha256'}
files=[root/'profile.toml',root/'task_plan.json',root/'README.txt',root/'.gitattributes',root/'.gitignore']
for folder in ['code','deploy','reference','spectrum','review','receipts']:
    files.extend(p for p in (root/folder).rglob('*') if p.is_file() and p.suffix in suffixes and '__pycache__' not in p.parts)
if (root/'REVIEW.md').exists():files.append(root/'REVIEW.md')
files=sorted(set(files),key=lambda p:p.relative_to(root).as_posix())
manifest='\n'.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix() for p in files)+'\n'
(root/'deployment.sha256').write_text(manifest,encoding='utf-8',newline='\n')
with tarfile.open(root/'deployment.tar.gz','w:gz') as t:
    for p in files+[root/'deployment.sha256']:t.add(p,arcname=p.relative_to(root).as_posix(),recursive=False)
print(f'Packaged {len(files)} source/receipt files; no eigenvectors included')
