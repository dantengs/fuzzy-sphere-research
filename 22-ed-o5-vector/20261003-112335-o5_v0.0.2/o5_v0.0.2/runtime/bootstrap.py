"""Build the isolated runtime exclusively from existing frozen/cached files."""
from pathlib import Path
import shutil,re,json,hashlib
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FROZEN=ROOT/'.agent-worktrees/Zhou_v0.0.3/Zhou_v0.0.1'
REVIEW=ROOT/'review/zhou_public_smalltest_20261001'
VENDOR=HERE/'vendor'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def patch_exact(text,patch):
    lines=patch.read_text(encoding='utf-8').splitlines(keepends=True)
    index=0;position=0
    while index<len(lines):
        if not lines[index].startswith('@@'):
            index+=1;continue
        index+=1;old=[];new=[]
        while index<len(lines) and not lines[index].startswith(('@@','diff --git')):
            line=lines[index]
            if line.startswith((' ','-')):old.append(line[1:])
            if line.startswith((' ','+')):new.append(line[1:])
            index+=1
        old=''.join(old);new=''.join(new)
        where=text.find(old,position)
        if where<0:raise RuntimeError(f'patch context missing: {patch.name}')
        text=text[:where]+new+text[where+len(old):]
        position=where+len(new)
    return text

def copy_package(source,name):
    target=VENDOR/name
    if not target.exists():shutil.copytree(source,target,ignore=shutil.ignore_patterns('.git','__pycache__'))
    return target

def main():
    VENDOR.mkdir(parents=True,exist_ok=True)
    fuzz=copy_package(ROOT/'Zhou_v0.0.1/upstream/FuzzifiED.jl','FuzzifiED')
    # The old local source subset omitted LICENSE. Restore the exact blob from
    # the independently cached upstream tree at the pinned public commit.
    license_source=ROOT/'review/paper_2609_35960_readonly_20260930/public_FuzzifiED/LICENSE'
    license_bytes=license_source.read_bytes()
    assert hashlib.sha1(f'blob {len(license_bytes)}\0'.encode()+license_bytes).hexdigest()=='baa976d7db7b2aea18df3dc8b0940bce8da659c5'
    (fuzz/'LICENSE').write_bytes(license_bytes)
    krylov=copy_package(ROOT/'review/exact_l_astra_research_20260920_193920/implementation/vendor/KrylovKit.jl-0.10.4','KrylovKit')
    for package in ('CGcoefficient','PackageExtensionCompat','VectorInterface'):
        source=next((REVIEW/'depot/packages'/package).iterdir())
        copy_package(source,package)
    comp=fuzz/'src/so3lver/core/comp_operator.jl'
    # Always reconstruct from the original read-only source, making reruns safe.
    source=ROOT/'Zhou_v0.0.1/upstream/FuzzifiED.jl/src/so3lver/core/comp_operator.jl'
    assert sha(source)=='2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a'
    text=source.read_text(encoding='utf-8')
    applied=[]
    for name in ('comp_operator_channel_owned.patch','comp_operator_assembly_num_th.patch'):
        patch=FROZEN/'patches'/name
        text=patch_exact(text,patch);applied.append({'patch':str(patch),'sha256':sha(patch)})
    comp.write_bytes(text.encode())
    assert sha(comp)=='192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da'
    krylov_source=ROOT/'review/exact_l_astra_research_20260920_193920/implementation/vendor/KrylovKit.jl-0.10.4/src/eigsolve/blocklanczos.jl'
    krylov_target=krylov/'src/eigsolve/blocklanczos.jl'
    krylov_patch=HERE/'patches/blocklanczos_direct_residual_norm.patch'
    backup=HERE/'patches/blocklanczos_unpatched.jl'
    backup.write_bytes(krylov_source.read_bytes())
    krylov_target.write_bytes(patch_exact(krylov_source.read_text(encoding='utf-8'),krylov_patch).encode())
    krylov_repair={'patch':str(krylov_patch),'patch_sha256':sha(krylov_patch),
                   'pre_sha256':sha(backup),'post_sha256':sha(krylov_target),
                   'reason':'Direct residual-vector norm avoids negative roundoff in Gram quadratic form; no clipping'}
    project=(REVIEW/'env/Project.toml').read_text(encoding='utf-8')
    (HERE/'Project.toml').write_text(project,encoding='utf-8')
    manifest=(REVIEW/'env/Manifest.toml').read_text(encoding='utf-8')
    for package in ('FuzzifiED','KrylovKit','CGcoefficient','PackageExtensionCompat','VectorInterface'):
        pattern=r'(\[\[deps\.'+package+r'\]\]\n)(.*?)(?=\n\[\[deps\.|\Z)'
        def change(match):
            block=re.sub(r'^(?:path|git-tree-sha1) = .*\n','',match[2],flags=re.M)
            return match[1]+f'path = "vendor/{package}"\n'+block
        manifest,count=re.subn(pattern,change,manifest,flags=re.S)
        assert count==1,package
    (HERE/'Manifest.toml').write_text(manifest,encoding='utf-8')
    receipt={'status':'sources_prepared','package':'FuzzifiED2.0.1',
             'upstream_commit':'877d1403f97a7044645af48df5caa8cd0e211a8a',
             'comp_operator_sha256':sha(comp),'patches':applied,
             'KrylovKit':'vanilla0.10.4 cached source plus local direct-residual-norm roundoff repair; not author LockedLanczos fork',
             'KrylovKit_repair':krylov_repair,
             'FuzzifiED_jll':'1.3.0+0 from existing main depot',
             'cached_depot_dependency':'E:/CodeXFiles/fuzzy sphere计算优化/.julia-depot; override O5_JULIA_DEPOT_CACHE',
             'network_downloads':False}
    (HERE/'source_provenance.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
