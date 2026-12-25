"""Preserve v0.3.5 spectrum steps, without fabricating missing fullQ inputs."""
from pathlib import Path
import shutil,json,hashlib,re
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'N12_blind_dual_gate_20261025'
SNAP=ROOT/'source_snapshot'

def copytree_files(source,dest):
    for p in source.rglob('*'):
        if p.is_file() and '__pycache__' not in p.parts:
            q=dest/p.relative_to(source);q.parent.mkdir(parents=True,exist_ok=True)
            if q.exists():assert q.read_bytes()==p.read_bytes(),str(q)
            else:shutil.copy2(p,q)

def prepare():
    for folder in ('blindpd','cluster','tests'):
        copytree_files(OLD/'source_snapshot'/folder,SNAP/folder)
    original=(SNAP/'blindpd/run.py').read_text(encoding='utf-8')
    prefix=original.split('    # ---- step 6a: exact recontraction (integer sector)')[0]
    start=prefix.index('    # v0.3.2 (A5): every input tree')
    stop=prefix.index('    input_tree_start = tree_hashes(input_roots)',start)
    replacement='''    # Spectrum-only adapter: fullQ is explicitly unavailable, not replaced by empty data.
    input_roots = [os.path.join(P(cfg["kk_export"]), f"N{N}") for N in sizes] + \\
                  [os.path.join(P(cfg["physics"]), f"N{N}") for N in sizes]
'''
    prefix=prefix[:start]+replacement+prefix[stop:]
    suffix='''    # No OPE coefficients are computed or imported in this scope.
    gates = dict(kappa_threshold=thr, kappa_rule=thr_info,
        max_sector_leak={N:G[N]["max_sector_leak"] for N in sizes},
        window_gauge_check={N:sds[N].gauge_check for N in sizes},
        windows=[w for N in sizes for w in G[N]["windows"]],
        target_source_windows={N:sorted(k for k,b in sds[N].blocks.items() if b.get("source_window")=="target") for N in sizes},
        max_copy_Delta_spread=float(copies.copy_Delta_spread.max()),
        raw_copy_class_inconsistent=int((~raw_phys.copy_class_consistent).sum()),
        insertion_tracks={k:names[v] for k,v in ins_track.items()},
        analysis_scope="integer_spectrum_only", OPE_status="new_mainchain_fullQ_not_available")
    W = lambda df,f:df.to_csv(os.path.join(out,f),index=False)
    W(prim,"primary_modes_all_copies.csv"); W(rep_prim,"primaries_per_N.csv")
    W(raw.drop(columns=["_r"]),"raw_levels_all_copies.csv"); W(raw_phys,"raw_levels_classified.csv")
    W(fam,"family_spans.csv"); W(trk,"primary_tracks.csv")
    W(nm.per_N_constants(sds,P(cfg["physics"]),thr,sizes),"normalization_constants.csv")
    json.dump(gates,open(os.path.join(out,"gates.json"),"w"),indent=1,default=float)
    end_hashes=tree_hashes(input_roots)
    if end_hashes != input_tree_start:sys.exit("input changed during spectrum run")
    missing=[k for k in READ_LOG if k not in end_hashes]
    if missing:sys.exit("binary read outside frozen input roots: "+str(missing[:3]))
    man=dict(pipeline_version=__version__,adapter="spectrum-only exact steps2-4, 20261028",
        config=cfg,config_sha256=sha256_file(cfg_path),code=code_manifest(root),
        input_files_sha256={k:v for k,v in sorted(end_hashes.items())},verified_binaries=len(READ_LOG),
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
        blind=True,created=datetime.datetime.now().isoformat(timespec="seconds"),
        note="No unblind/published table read; new-mainchain OPE is explicitly pending fullQ.")
    man["outputs"]={f:sha256_file(os.path.join(out,f)) for f in sorted(os.listdir(out)) if f!="MANIFEST.json"}
    json.dump(man,open(os.path.join(out,"MANIFEST.json"),"w"),indent=1,default=str)
    print("SPECTRUM_ONLY_DONE",thr,"tracks",len(trk),flush=True)

if __name__=="__main__":main(sys.argv[1],sys.argv[2])
'''
    (SNAP/'blindpd/run_spectrum_only.py').write_text(prefix+suffix,encoding='utf-8')
    base=json.loads((OLD/'config/gate090.json').read_text(encoding='utf-8'))
    # Own immutable input copies. No change to the earlier partial input tree.
    for n in range(5,12):
        copytree_files(Path(base['kk_export'])/f'N{n}',ROOT/f'inputs/kk/N{n}')
        copytree_files(Path(base['physics'])/f'N{n}',ROOT/f'inputs/physics/N{n}')
    copytree_files(ROOT/'exported/mainchain/kk/N12',ROOT/'inputs/kk/N12')
    physics=ROOT/'inputs/physics/N12';physics.mkdir(parents=True,exist_ok=True)
    for prefix0 in ('parity_20261013','ope3_20261012','supp_v0116_20261012'):
        for p in (ROOT/'cluster_records'/prefix0/'N12').iterdir():
            if p.is_file():shutil.copy2(p,physics/p.name)
    (ROOT/'config').mkdir(exist_ok=True)
    plans={}
    for tag,w in [('090',.9),('085',.85)]:
        cfg={k:v for k,v in base.items() if not(k.startswith('ope') or k.startswith('stageB'))}
        cfg['run_id']=f'N12_mainchain_spectrum_{tag}_20261028';cfg['status']='spectrum_blind_OPE_pending_fullQ'
        cfg['kk_export']=str(ROOT/'inputs/kk');cfg['physics']=str(ROOT/'inputs/physics')
        cfg['raw_class_weight']=w;cfg['raw_class_rule']=dict(base['raw_class_rule'],gate=w)
        cfg['window_policy_N12']='3889 mainchain, twelve integer source blocks L0-3; guarded IDs taken from complete new KK edges, no manual promotion'
        p=ROOT/f'config/gate{tag}.json';p.write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
        plans[tag]=hashlib.sha256(p.read_bytes()).hexdigest()
        # Regression config reads the accepted old shadow inputs, no exporter changes.
        baseline=json.loads((OLD/f'config/gate{tag}.json').read_text(encoding='utf-8'))
        baseline['run_id']=f'spectral_adapter_shadow_regression_{tag}'
        (ROOT/f'config/baseline{tag}.json').write_text(json.dumps(baseline,ensure_ascii=False,indent=2),encoding='utf-8')
    (ROOT/'frozen_spectral_plan.json').write_text(json.dumps({'configs':plans,
        'core_source_unchanged':True,'adapter_scope':'exact original run.py prefix through step4; no OPE path invoked',
        'adapter_sha256':hashlib.sha256((SNAP/'blindpd/run_spectrum_only.py').read_bytes()).hexdigest(),
        'old_main_sha256':hashlib.sha256(original.encode()).hexdigest(),
        'kappa_rule':base['kappa_rule'],'no_cluster_writes':True},ensure_ascii=False,indent=2),encoding='utf-8')
    print('Prepared immutable local inputs and spectrum-only configurations')

if __name__=='__main__':prepare()
