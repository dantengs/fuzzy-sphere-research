"""Freeze small source tables into a portable, versioned analysis directory."""
from pathlib import Path
import hashlib,json,shutil

PHYSICS_FILES=('spectrum.tsv','parity.csv','parity_kk.csv','kk_projected_states.csv',
               'kk_channel_coverage.csv','coverage_run.toml','coverage.toml','manifest.toml',
               'ope3.toml','ope3_named.csv','ope3_phiphi_spin.csv','ope3_phiphi_spin_parity.csv')
def prepare_inputs(destination, release, supplement, paper, cg, sizes):
    destination=Path(destination);manifest=[]
    def copy(src,dst,required=True):
        src=Path(src)
        if not src.exists():
            if required:raise FileNotFoundError(src)
            return
        dst.parent.mkdir(parents=True,exist_ok=True)
        digest=hashlib.sha256(src.read_bytes()).hexdigest()
        if dst.exists():
            if hashlib.sha256(dst.read_bytes()).hexdigest()!=digest:
                raise ValueError(f'Frozen input changed: {dst}; use a new destination.')
        else:shutil.copy2(src,dst)
        manifest.append(dict(path=str(dst.relative_to(destination)).replace('\\','/'),sha256=digest,bytes=dst.stat().st_size,source=str(src.resolve())))
    for n in sizes:
        for f in PHYSICS_FILES:copy(Path(release)/'inputs'/f'N{n}'/f,destination/'physics'/f'N{n}'/f,required=f in PHYSICS_FILES[:5] or f=='ope3.toml')
        for f in ('xy_blocks_raw.csv','validation.json','run_manifest.toml','export_verification.toml'):
            copy(Path(supplement)/'fullQ'/f'N{n}'/f,destination/'fullQ'/f'N{n}'/f,required=f in ('xy_blocks_raw.csv','validation.json'))
        for f in ('xy_blocks_raw.csv','projected_catalog.csv','kk_coverage.csv','validation.json','stageB_manifest.toml','input_binding.toml','raw_current_control.toml'):
            copy(Path(supplement)/'stageB'/'half'/f'N{n}'/f,destination/'half'/f'N{n}'/f,required=f in ('xy_blocks_raw.csv','projected_catalog.csv','validation.json'))
    for f in ('table_vi_paper_inventory.csv','table_vi_coverage.csv','source_manifest.csv','README.md'):
        copy(Path(paper)/f,destination/'paper'/f)
    copy(Path(paper)/'tableVI_page16.png',destination/'paper'/'tableVI_page16.png',required=False)
    for f in ('cg_factors.json','tensor_odd_crosssector_audit.json','local_ph_fock_check.json','NORMALIZATION_REVIEW.txt'):
        copy(Path(cg)/f,destination/'cg'/f)
    (destination/'source_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    return manifest

if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('destination','release','supplement','paper','cg'):a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--sizes',default='5,6,7,8,9,10');v=a.parse_args()
    m=prepare_inputs(v.destination,v.release,v.supplement,v.paper,v.cg,[int(n) for n in v.sizes.split(',')])
    print(f'Frozen {len(m)} input tables; old snapshots were not overwritten.')
