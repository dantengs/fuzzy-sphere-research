from pathlib import Path
import hashlib,json,sys
H=Path(__file__).resolve().parent
N=int(sys.argv[1]) if len(sys.argv)>1 else 6
source=H/f'spectrum_tests/N{N}_final'
values=dict(schema='tuned-postprocess-v1',N=N,g=.95,source_minimum_count=10,
 package_sha256='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1',
 comp_operator_sha256='93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600',
 spectrum_runner_sha256=hashlib.sha256((H/'run_tuned_spectrum.jl').read_bytes()).hexdigest(),
 legacy_basis_sha256=(source/'segment_spaces.ckpt/sha256.txt').read_text(encoding='utf-8').strip())
(H/f'post_tests/profile_n{N}_final.toml').write_text(''.join(k+' = '+json.dumps(v)+'\n' for k,v in values.items()),encoding='utf-8')
