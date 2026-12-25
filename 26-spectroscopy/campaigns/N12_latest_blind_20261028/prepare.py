"""Prepare an isolated, answer-free N12 analysis; no previous result is copied."""
from pathlib import Path
import hashlib, json, shutil, datetime

ROOT=Path(__file__).resolve().parent
CORE=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.0_20261025')
RAW=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_formal_v050_N12main_20261028\inputs')
CG=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\Nle10_corrected_release_20261019\inputs\cg')
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

def main():
    for name in ['inputs','downloads','config','logs','source_snapshot','results']:
        (ROOT/name).mkdir(exist_ok=True)
    for folder in ['blindpd','tests','cluster']:
        dest=ROOT/'source_snapshot'/folder
        if dest.exists(): raise RuntimeError('Refuse existing snapshot '+str(dest))
        shutil.copytree(CORE/folder,dest,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    (ROOT/'source_snapshot/config').mkdir()
    for name in ['descendant_span_v1.json','harden_v1.json']:
        shutil.copy2(CORE/'config'/name,ROOT/'source_snapshot/config'/name)
    # These inputs are raw generator overlaps and parity, never classifications or OPE values.
    for N in range(6,11):
        shutil.copytree(RAW/'kk'/f'N{N}',ROOT/'inputs/kappa_pool/kk'/f'N{N}')
        dest=ROOT/'inputs/kappa_pool/physics'/f'N{N}'
        dest.mkdir(parents=True)
        shutil.copy2(RAW/'physics'/f'N{N}'/'parity.csv',dest/'parity.csv')
    for name in ['cg_factors.json','signed_cg_certificates.json']:
        dest=ROOT/'inputs/theory'/name;dest.parent.mkdir(exist_ok=True)
        shutil.copy2(CG/name,dest)
    rule=ROOT/'source_snapshot/config/descendant_span_v1.json'
    cfg=dict(run_id='N12_latest_answer_free_20261028',sizes=[12],Delta_max=6.25,L_max=4,
       kk_export=str(ROOT/'inputs/kk'),physics=str(ROOT/'inputs/physics'),
       ope_export=str(ROOT/'inputs/ope'),raw_class_weight=.90,
       raw_class_rule=dict(gate=.90,no_family_coverage_max_descendant_weight=.30),
       family_max_level=7,family_Delta_margin=.5,
       family_rule=dict(null_singular_value=.3,multiplicity='3d generic-Delta P^n spin content',identity_has_no_family=True),
       copy_match_tol=.02,kappa_rule=dict(pool_sizes=[6,7,8,9,10],search_range=[.001,10**-.5],bin_width_log10=.25),
       descendant_span=dict(rule_config=str(rule),rule_sha256=sha(rule),option='B'),
       stageB=[],blind=True,stageB_policy='N12 half-integer independent KK absent: excluded, never filled with production values',
       answer_policy='No historical classifications, OPE coefficients, published tables, or prior result manifests are analysis inputs. Same-run re-execution is an internal reproducibility check only.',
       threshold_policy='Compute from raw N6-10 KK matrices by frozen valley rule; no old threshold value read.',
       scope='N12 integer L0-3 source, L4 guard only, Delta<=6.25; fullQ scalar source Delta<=5, insertion ranks 0-3.',
       sensitivity_gates=[.85,.95],fits=False)
    dump(ROOT/'config/blind_N12.json',cfg)
    (ROOT/'config'/'hardening_template.json').write_bytes((CORE/'config/harden_v1.json').read_bytes())
    dump(ROOT/'PREANALYSIS_PLAN.json',dict(created=datetime.datetime.now(datetime.timezone.utc).isoformat(),
         analysis_started=False,configuration=cfg,
         frozen_source_sha256={str(p.relative_to(ROOT/'source_snapshot')):sha(p) for p in sorted((ROOT/'source_snapshot').rglob('*')) if p.is_file()},
         forbidden_inputs=['previous runs/results','published tables','ope3 named:* fields','xy_blocks_raw.csv numerical values','historical OPE per_N_rows.csv'],
         internal_checks=['payload SHA','column/gauge binding','Gram positivity','norm capture','parity selection','same-run reproducibility','window shrink','threshold x1/3 and x3','S3/S4 conflict propagation'],
         primary_gate=.9,sensitivity_only_gates=[.85,.95]))
    print('Prepared isolated source and raw calibration inputs; no result tables copied.')

if __name__=='__main__':main()
