import hashlib,json
from pathlib import Path
root=Path.cwd(); old=root/'beta_v0.3.2'; new=root/'beta_v0.3.3'
paths=['VERSION','RELEASE_NOTES.md','solver_env/Project.toml','research/so5_exactl_reduction_20260921/arpack_adapter.jl','research/so5_exactl_reduction_20260921/solve_saved.jl','research/so5_exactl_reduction_20260921/solve_saved_irrep.jl']
d={'base_version':'beta_v0.3.2','new_version':'beta_v0.3.3','scope':'ARPACK entrypoint delta; N10 target source is separately archived per job','files':[]}
for x in paths:
    p=new/x;b=old/x
    d['files'].append({'path':x,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'baseline_sha256':hashlib.sha256(b.read_bytes()).hexdigest() if b.exists() else None})
(new/'ARPACK_DELTA_MANIFEST.json').write_text(json.dumps(d,indent=2),encoding='utf-8')
