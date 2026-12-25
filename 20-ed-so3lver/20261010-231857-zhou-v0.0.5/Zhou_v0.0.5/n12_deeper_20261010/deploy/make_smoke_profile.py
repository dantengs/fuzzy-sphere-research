"""Create an explicitly small-N .95 test profile; never a production coupling receipt."""
import hashlib,json,sys
from pathlib import Path
n=int(sys.argv[1]);source=Path(sys.argv[2]);dest=Path(sys.argv[3]);code=Path(sys.argv[4])
assert n in (4,6,8)
values=dict(schema='tuned-postprocess-v1',N=n,g=.95,source_minimum_count=10,
 package_sha256='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1',
 comp_operator_sha256='93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600',
 spectrum_runner_sha256=hashlib.sha256((code/'run_tuned_spectrum.jl').read_bytes()).hexdigest(),
 legacy_basis_sha256=(source/'segment_spaces.ckpt/sha256.txt').read_text().strip())
dest.parent.mkdir(parents=True,exist_ok=True)
text=''.join(f'{k} = {json.dumps(v)}\n' for k,v in values.items())
if dest.exists():assert dest.read_text()==text
else:dest.write_text(text)
