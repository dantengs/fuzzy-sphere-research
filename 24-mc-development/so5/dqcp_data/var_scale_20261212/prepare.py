"""Freeze old geometry and a disjoint RNG namespace. Run from dqcp_standalone."""
import json
from pathlib import Path
out = Path(__file__).resolve().parent
for n, train, test in [(8,128,256),(12,256,512)]:
    old = json.loads(Path(f'../results/so5_ed_audit_20261212/source/stage1_N{n}_g1.0_main.json').read_text())
    cfg = json.loads(Path('configs/blind_n12.json').read_text())
    for k in ('slices','g','step','dt','bridge_weight','bridge_geometry','collective_step',
              'bridge_theta0','warmup','block_length','measure_every','init_mode'):
        cfg[k]=old[k]
    cfg.update(n=n, chain_id=0, root_seed=2026121207, task_id=f'var-scale-20261212-n{n}',
               checkpoint_every=500, trace=0, pairs=old['plan']['pairs'],relatives=old['plan']['relatives'])
    study=dict(config=cfg,train=train,test=test,training_ids='id % 3 == 0',t0=.08,td=.24,
               window=old['plan']['multiplet_fit_window'],shift=.20,
               rules=dict(z=2.5,min_snr=3,max_relative_se=.35))
    (out/f'n{n}.json').write_text(json.dumps(study,indent=1)+'\n')
