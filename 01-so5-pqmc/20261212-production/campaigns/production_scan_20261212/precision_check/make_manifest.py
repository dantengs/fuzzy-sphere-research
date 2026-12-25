"""Record the candidate scripts and independent reference Python source bytes."""
import hashlib,json
from pathlib import Path
root=Path(__file__).resolve().parents[3]
here=Path(__file__).resolve().parent
reference=root/'dqcp_standalone/reference/dqcp_v2'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
files={str(p.relative_to(reference)).replace('\\','/'):sha(p) for p in sorted(reference.rglob('*.py'))}
if not files:raise RuntimeError('missing reference source')
manifest={'schema':'dqcp-precision-bundle/1','spot_check_sha256':sha(here/'spot_check.py'),
          'sbatch_sha256':sha(here/'spot_check.sbatch'),
          'spot_source_sha256':sha(here/'spot_matrices.cpp'),
          'build_script_sha256':sha(here/'build_spot.sh'),'reference_files':files}
out=here/'bundle_manifest.json'
out.write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n',encoding='utf8')
print('reference files:',len(files),'bundle manifest SHA256:',sha(out))
