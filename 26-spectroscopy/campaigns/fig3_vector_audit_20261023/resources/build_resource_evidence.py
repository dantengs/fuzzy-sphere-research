"""Read small saved telemetry; exact integer basis coefficients; no physical solve."""
from pathlib import Path
import csv, hashlib, json, re, runpy, tomllib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OPT = Path(r'E:\CodeXFiles\fuzzy sphere计算优化')
segment_source = OPT/'ope_route/n11_dimensions.py'
seg = runpy.run_path(str(segment_source))
single_flavor, weight = seg['single_flavor'], seg['weight_count']

def count_s0(n):
    single = single_flavor(n)
    spaces = {}
    coeff = 0
    for ne in range(0, 2*n+1, 2):
        def red(l):
            return weight(single,ne,0,2*l)-weight(single,ne,2,2*l)
        mult = {l:red(l)-red(l+1) for l in range(n*n//4+1)}
        assert min(mult.values()) >= 0
        spaces[ne] = {l:c for l,c in mult.items() if c}
        coeff += 8*(weight(single,ne,0,0)+weight(single,ne,0,2))*sum(mult.values())
    d = sum(m*spaces[2*n-ne].get(l,0) for ne,row in spaces.items() for l,m in row.items())
    tr = sum(spaces.get(n,{}).values())
    return {'N':n,'D':d,'D_Xplus':(d+tr)//2,'D_Xminus':(d-tr)//2,
            's0_dense_basis_bytes':coeff,'s0_dense_basis_GiB':coeff/2**30}

def sha(p):
    return {'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}

sources = [segment_source, ROOT/'N13_N14_vst_resource_estimate_20261023/runtime_evidence.json',
           ROOT/'paper2306_all_figures_20261023/tuning_details/all_saved_tuning_F.csv']
counts = [count_s0(n) for n in range(5,13)]
telemetry=[]
for n in range(5,11):
    folder = OPT/f'review/cov_n5_n9_20261012/evidence/new/N{n}' if n<=9 else OPT/'review/n10_hiscalar_3334/results/hiscalar_3334/N10'
    p = folder/'stages.tsv'
    sources.append(p)
    rows=list(csv.DictReader(p.read_text(encoding='utf-8-sig').splitlines(),delimiter='\t'))
    # Only initial setup and first L0 group. Excludes higher L and later census growth.
    selected=[]
    for row in rows:
        if row['label'] == 'asm_H_s0_s0_L1' or row['label']=='seg_H_01': break
        selected.append(row)
    eig=[r for r in selected if r['label'].startswith('eig_s0_s0_L0_')]
    assert len(eig)==2
    asm=next(r for r in selected if r['label']=='asm_H_s0_s0_L0')
    d=int(re.search(r'D=(\d+)',asm['detail'])[1])
    assert counts[n-5]['D']==d
    telemetry.append({'N':n,'source':str(p),'threads':int(eig[0]['threads']),
                      'blas':int(eig[0]['blas']),'D':d,'selected_rows':selected,
                      'eig_both_seconds':sum(float(r['wall_s']) for r in eig),
                      'selected_stage_sum_seconds':sum(float(r['wall_s']) for r in selected),
                      'selected_cumulative_HWM_GiB':max(int(r['hwm_kib']) for r in selected)/2**20})
raw=json.loads(sources[1].read_text(encoding='utf-8'))
assert counts[6]['D']==raw['N11_same_Tcc_L0_context']['full_dimension']
assert counts[7]['D']==raw['current_Tcc_N12_provenance']['selected_blocks'][0]['full_dimension']
rows=list(csv.DictReader(sources[2].read_text(encoding='utf-8-sig').splitlines()))
groups={}
for row in rows:
    g=round(float(row['g']),12)
    groups.setdefault(g,[]).append(int(row['N']))
common=[{'g':g,'N':sorted(set(ns))} for g,ns in groups.items() if len(set(ns))>=2]
out={'scope':'No ED, basis construction, remote inventory or submission. Integer coefficient counting and local telemetry only.',
     'counts':counts,'initial_L0_telemetry':telemetry,'N11_Tcc_L0':raw['N11_same_Tcc_L0_context'],
     'N12_Tcc_L0':raw['current_Tcc_N12_provenance']['selected_blocks'][0],
     'N12_small_window_ground':next(r for r in raw['N12_small_window_tuning_Job3083']['final_ordinary_target_eigensolves'] if r['role']=='ground'),
     'N12_shared_geometry':raw['current_Tcc_N12_provenance']['shared_geometry_load_build_seconds'],
     'N12_file_footprints':raw['N12_existing_file_footprints'],
     'N12_historical_remote_source_sha':raw.get('remote_sources',[]),
     'common_g_saved_receipts':sorted(common,key=lambda r:(-len(r['N']),r['g'])),
     'sources':[sha(p) for p in sources],
     'diagonal_Q_source_proof':[sha(p) for p in [
       OPT/'review/tcc_v0115_resume_20261012/code/Tcc_v0.0.1/src/edges.jl',
       OPT/'review/tcc_v0115_resume_20261012/code/Tcc_v0.0.1/src/model.jl',
       OPT/'n12_kk_ope_20261002/vendor/FuzzifiED.jl/src/models/sphere_obs.jl',
       OPT/'n12_kk_ope_20261002/vendor/FuzzifiED.jl/src/so3lver/core/comp_space.jl',
       OPT/'n12_kk_ope_20261002/vendor/FuzzifiED.jl/src/so3lver/core/seg_space.jl']]}
(HERE/'resource_evidence.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
for r in counts: print(r)
for r in telemetry: print('N',r['N'],'eigboth',r['eig_both_seconds'],'selected',r['selected_stage_sum_seconds'],'HWM',r['selected_cumulative_HWM_GiB'])
print('COMMON',out['common_g_saved_receipts'])
