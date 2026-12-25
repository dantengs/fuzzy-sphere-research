import pathlib,csv,hashlib,json,tarfile
r=pathlib.Path(__file__).parent;remote='/nfs/work/researcher/Tcc_N9_L4_Recompute_20261012'
core='b68f728b8a3fe9e59aad2f5691d292e78517b69a9390f2e9df50d952b360ecb7'
src=pathlib.Path('review/cov_n5_n9_20261012/evidence/new/N9/summary.tsv')
with src.open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
rows=[x for x in rows if x['L']=='4'];assert len(rows)==1741
with (r/'old_L4.tsv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
for N,name in [(4,'smoke_N4'),(6,'smoke_N6'),(9,'N9')]:
    real=N==9
    profile=f'''N = {N}
g = {0.9149510000000001 if real else 0.95!r}
out = "{remote}/results/{name}"
core_sha = "{core}"
segment_checkpoint = "{'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/cov_v0114/N9/segment_spaces.ckpt' if real else ''}"
basis_sha = "{'795f78a1cb6c8fe8ab39e2b0ba3837ebf4d17f8672590ebbeb7df84aa8e2fbdf' if real else ''}"
workers = 64
tol = 1.0e-12
guard = 1.0e-5
max_nev = {768 if real else 32}
E0 = {12.484141242664396 if real else 0.0!r}
alpha = {0.6006244957373619 if real else 1.0!r}
delta_cut = {8.0 if real else 0.0!r}
reference_tsv = "{remote+'/old_L4.tsv' if real else ''}"
'''
    blocks=[(0,0,192),(0,1,493),(0,2,120),(1,1,192),(1,2,120),(2,2,120)] if real else [(0,0,4),(1,1,4)]
    profile+=''.join(f'\n[[blocks]]\nsA = {a}\nsB = {b}\nnev = {k}\n' for a,b,k in blocks)
    (r/(name+'.toml')).write_text(profile,encoding='utf-8',newline='\n')
files=['recompute.jl','run_guard.py','n9_l4.sbatch','old_L4.tsv','smoke_N4.toml','smoke_N6.toml','N9.toml']
sha={p:hashlib.sha256((r/p).read_bytes()).hexdigest() for p in files}
(r/'SHA256SUMS').write_text(''.join(h+'  '+p+'\n' for p,h in sha.items()),newline='\n')
receipt=dict(scope='all six N9 L4 pairs, fresh spectrum and post-polish numerical gates; no KK/OPE replacement',N=9,g=0.9149510000000001,
    original_source_states_L4=1741,requested_physical_cores=64,Slurm_mem='85G',node_constraint='epyc9755',
    core_tag='Tcc_v0.1.15',core_commit='6e2f75ef925f948d89c66496611316958bf7da47',core_tree_sha256=core,
    source_basis_sha256='795f78a1cb6c8fe8ab39e2b0ba3837ebf4d17f8672590ebbeb7df84aa8e2fbdf',files_sha256=sha)
(r/'submission_profile.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
with tarfile.open(r/'submission_bundle.tgz','w:gz') as t:
    for p in files+['SHA256SUMS','submission_profile.json']:t.add(r/p,arcname=p)
print('bundle_SHA256',hashlib.sha256((r/'submission_bundle.tgz').read_bytes()).hexdigest())
