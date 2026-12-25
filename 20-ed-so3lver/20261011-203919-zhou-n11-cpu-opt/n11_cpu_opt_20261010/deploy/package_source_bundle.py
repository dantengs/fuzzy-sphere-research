import hashlib,json,tarfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
selected=[]
for folder in ('production','reference','migration','benchmark','review','deploy','audit','ope'):
    for p in (root/folder).rglob('*'):
        if p.is_file() and p.suffix in ('.jl','.py','.toml','.sh','.sbatch') and '__pycache__' not in p.parts:
            selected.append(p)
selected.sort(key=lambda p:p.relative_to(root).as_posix())
selected.append(root/'ope/frozen_input_identity.json')
manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n' for p in selected)
(root/'core_deployment.sha256').write_text(manifest,encoding='utf-8',newline='\n')
continuation=[root/'deploy'/n for n in ('continue_gate.py','continue.sh','continue.sbatch','production_affinity.py')]
(root/'continuation_deployment.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n' for p in continuation),encoding='utf-8',newline='\n')
with tarfile.open(root/'source_bundle.tar.gz','w:gz') as t:
    for p in selected+[root/'core_deployment.sha256',root/'continuation_deployment.sha256']:
        t.add(p,arcname=p.relative_to(root).as_posix())
receipt=dict(destination='/nfs/work/researcher/Zhou005_N11CPUOpt_20261010',host='ResearchCluster',files=len(selected),bundle_sha256=hashlib.sha256((root/'source_bundle.tar.gz').read_bytes()).hexdigest(),manifest_sha256=hashlib.sha256((root/'core_deployment.sha256').read_bytes()).hexdigest())
(root/'receipts/deployment_bundle.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt))
