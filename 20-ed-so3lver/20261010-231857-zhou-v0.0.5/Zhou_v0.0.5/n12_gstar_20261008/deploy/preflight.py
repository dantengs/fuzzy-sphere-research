"""Read-only tuned-profile and imported-basis preflight; no old eigenstate import."""
import hashlib,json,sys,tomllib
from pathlib import Path
root=Path(sys.argv[1])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=tomllib.loads((root/'profile.toml').read_text())
selection=root/'receipts/selected_g.json';s=json.loads(selection.read_text())
assert sha(selection)==p['selection_receipt_sha256']=='f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390'
assert s['status']=='finite_N_tuned_condition_validated' and s['N']==p['N']==12
assert s['g']==p['g']==1.0092383457693275 and abs(s['F'])<=1e-5 and s['bracket_width']<=1e-4
assert s['bracket'][0]<=s['g']<=s['bracket'][1]
assert sha(root/'code/run_tuned_spectrum.jl')==p['spectrum_runner_sha256']
for target in ('ground','current','stress'):
    assert p['anchors'][target]==s['final']['targets'][target]['energy']
for family,field in (('integer_basis_origin','legacy_basis_sha256'),('half_basis_origin','half_legacy_basis_sha256')):
    name='segment_spaces.ckpt' if family.startswith('integer') else 'segment.ckpt'
    assert (root/f'inputs/{family}/{name}/sha256.txt').read_text().strip()==p[field]
print('NEW_GSTAR_PROFILE_PREFLIGHT_PASS (full basis payload SHA checks occur on compute node)')
