"""Freeze v0.3.5 source and two parameter-only weight-gate configurations."""
from pathlib import Path
import hashlib,json,shutil
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parent
PIPE=ROOT.parent.parent/'fuzzy sphere计算优化/analysis/blind_pd_pipeline'
PACKAGE=PIPE.parent/'N12_Lle3_preliminary_20261025'
SNAP=ROOT/'source_snapshot'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def run():
    source={}
    for dirname in ('blindpd','cluster','tests'):
        for p in sorted((PIPE/dirname).iterdir()):
            if p.is_file() and p.suffix in ('.py','.jl','.sh','.sbatch'):
                rel=Path(dirname)/p.name;dst=SNAP/rel
                dst.parent.mkdir(parents=True,exist_ok=True)
                if dst.exists() and sha(dst)!=sha(p):raise ValueError('refuse changed source snapshot '+str(rel))
                if not dst.exists():shutil.copy2(p,dst)
                source[str(rel).replace('\\','/')]=sha(dst)
    for f in ('VERSION','CODE_MANIFEST_v0.3.5.sha256'):
        dst=SNAP/f
        if not dst.exists():shutil.copy2(PIPE/f,dst)
        assert sha(dst)==sha(PIPE/f)
    base=json.loads((PACKAGE/'03_blind_results_dev_env/blind_v6.json').read_text(encoding='utf-8'))
    assert base==json.loads((PIPE/'config/blind_v6.json').read_text(encoding='utf-8'))
    (ROOT/'config').mkdir(exist_ok=True)
    configs={}
    for label,gate in [('090',.90),('085',.85)]:
        cfg=json.loads(json.dumps(base))
        cfg['run_id']='N12_gate'+label+'_20261025'
        cfg['status']='N12_partial_Lle3_dual_weight_gate_blind_local_pinned_versions'
        cfg['raw_class_weight']=gate;cfg['raw_class_rule']['gate']=gate
        def absolute(p):return str((PIPE/p).resolve())
        for k in ('kk_export','ope_export','physics','ope_per_N_rows'):
            cfg[k]=absolute(cfg[k])
        for spec in cfg.get('stageB',[]):
            for k in ('export','production_rows','rawtarget'):
                if k in spec:spec[k]=absolute(spec[k])
        cfg['stageB_imagenorm']=absolute(base.get('stageB_imagenorm','inputs/stageB_imagenorm_20261022/imgnorm_v2.csv'))
        cfg['ope_fullq_rows_extra']={k:absolute(v) for k,v in cfg.get('ope_fullq_rows_extra',{}).items()}
        path=ROOT/f'config/gate{label}.json'
        if path.exists() and json.loads(path.read_text(encoding='utf-8'))!=cfg:
            raise ValueError('refuse changed frozen config '+label)
        path.write_text(json.dumps(cfg,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        configs[label]={'path':str(path),'sha256':sha(path),'raw_class_weight':gate}
    c0=json.loads((ROOT/'config/gate090.json').read_text(encoding='utf-8'))
    c1=json.loads((ROOT/'config/gate085.json').read_text(encoding='utf-8'))
    differences={k for k in c0 if c0[k]!=c1[k]}
    assert differences=={'run_id','raw_class_weight','raw_class_rule'},differences
    assert c0['kappa_rule']==c1['kappa_rule']==base['kappa_rule']
    manifest={'created_UTC':datetime.now(timezone.utc).isoformat(),'source_root':str(PIPE),
       'package':str(PACKAGE),'source_snapshot':str(SNAP),'source_sha256':source,
       'package_base_config_sha256':sha(PACKAGE/'03_blind_results_dev_env/blind_v6.json'),
       'configs':configs,'scientific_difference':'raw_class_weight and descriptive raw_class_rule.gate only; kappa and source windows unchanged',
       'environment_requirement':{'python':'3.10.12','numpy':'2.2.6','pandas':'2.3.3'},
       'scope':'N12 analysis, full N5..12 context preserves original kappa pooling and primary trajectories; StageBhalf N5..11 only',
       'blind_procedure':'no unblind command or published-label input; configuration fixed before execution',
       'cluster_actions':'none; all runs local'}
    (ROOT/'frozen_plan.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('Frozen source files',len(source),'configs',list(configs))

if __name__=='__main__':run()
