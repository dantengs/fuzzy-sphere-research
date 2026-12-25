"""Local/static review of exact source selection, coverage, memory and package."""
from pathlib import Path
import ast
import csv
import hashlib
import json
import tomllib
import zipfile

ROOT=Path(__file__).resolve().parent
GIB=1024**3

def main():
    spec=json.loads((ROOT/'input_spec.json').read_text())
    toml=tomllib.loads((ROOT/'input_spec.toml').read_text())
    assert spec==toml
    inv=json.loads((ROOT/'cluster_inventory.json').read_text())
    sources=spec['sources'];assert len(sources)==7
    assert {L:sum(x['L']==L for x in sources) for L in range(4)}=={0:1,1:3,2:2,3:1}
    assert all(x['C2'] in [15,20] and x['Delta']<=6.8 for x in sources)
    assert sum(x['Delta']<=6.25 for x in sources)==3
    assert len(inv['archive_members'])==12
    original_meta=json.loads((ROOT/'reference/stageB_meta.json').read_text())
    parity_checks=0
    for km in original_meta['kk_modes'].values():
        for mode in km['modes']:
            assert mode['P']==mode['pseg']*(-1)**(11+km['L'])
            parity_checks+=1
    assert all(x['sha256']==inv['archive_members'][f'Tcc_XY_Missing_20261017/stageB/half/N11/windows/L{x["L"]}.ckpt/payload.jls'] for x in spec['windows'])
    old=ROOT/'reference/historical.log'
    assert 'RESUME_256C_ALL_PASS' in old.read_text()
    for p in ROOT.glob('*.py'):ast.parse(p.read_text(encoding='utf-8'))
    runtime=json.loads((ROOT/'RUNTIME_CHECKS.json').read_text())
    assert all(x['exit_code']==0 for x in runtime['checks'])
    assert runtime['cluster_job_submitted'] is False
    code=(ROOT/'targeted_kk.jl').read_text()
    # Forbid scientific task expansion, solver fallbacks, and large source caches.
    for text in ['Tcc._target_window(', 'Tcc._complement_check(', 'Tcc.BuildCompOperator(', 'Tcc.post_h(', 'Tcc.post_c(']:
        assert text not in code,text
    assert 'chunk=1' in code and 'for li in 0:3' in code
    assert 'Dict(L=>' not in code
    sbatch=(ROOT/'targeted_N11.sbatch').read_text()
    for text in ['--mem=490G','--cpus-per-task=96','--nodelist=xeon8474c-512-1','--exclusive','--require-restored',
                 'srun --ntasks=1 --cpus-per-task=96']:
        assert text in sbatch
    assert spec['workers']==96 and spec['slurm_memory_mib']==490*1024
    edges=[]
    for L,n in [(0,1),(1,3),(2,2),(3,1)]:
        for lf in ([1] if L==0 else [L-1,L,L+1]):edges.append((L,lf))
    assert len(edges)==10 and max(x[1] for x in edges)==4
    report=dict(source_count=7,states_in_requested_report_window=3,directed_edges=edges,
        raw_source_dmax=6.8,source_Lmax=3,target_Lmax=4,new_eigensolve=False,
        window_restore_GiB=sum(x['payload_bytes'] for x in spec['windows'])/GIB,
        max_full_target_vector_GiB=max(x['vector_bytes'] for x in spec['windows'])/GIB,
        max_selected_source_vector_GiB=max(8*x['dim']*sum(y['L']==x['L'] for y in sources) for x in sources)/GIB,
        simultaneous_full_source_and_target=False,operator_reserve_GiB=128,
        julia_soft_limit_GiB=0.85*490,external_stop_GiB=0.95*490,slurm_limit_GiB=490,node='xeon8474c-512-1',workers=96,
        operator_reserve_is_measured_peak=False,historical_job=4887,historical_success=True,
        historical_requested_memory_GiB=300,historical_MaxRSS_available=False,
        live_original_windows_available=all(x['live_exists'] for x in inv['live_inputs']),
        restored_payloads_currently_verified=False,
        archive_historical_member_hashes_match=True,archive_current_full_hash_recomputed=False,
        source_tree_sha_verified=True,submitted=False,remote_files_modified=False,
        inherited_parity_mode_checks=parity_checks,
        scope='Local review package; restoration + per-job live memory/input gates precede production',
        static_checks='passed')
    (ROOT/'REVIEW_CHECKS.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    # Exclude restored large inputs and results. The hash list covers the exact
    # runnable package, including itself only through the ZIP container manifest.
    paths=sorted(p for p in ROOT.rglob('*') if p.is_file() and p.name not in
      ['REVIEW_FILES.sha256','N11_targeted_KK_xeon1.zip'] and not any(x in p.parts for x in ['restored_inputs','results','__pycache__']))
    manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(ROOT).as_posix()+'\n' for p in paths)
    (ROOT/'REVIEW_FILES.sha256').write_text(manifest,encoding='utf-8',newline='\n')
    with zipfile.ZipFile(ROOT/'N11_targeted_KK_xeon1.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in paths+[ROOT/'REVIEW_FILES.sha256']:z.write(p,p.relative_to(ROOT).as_posix())
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
