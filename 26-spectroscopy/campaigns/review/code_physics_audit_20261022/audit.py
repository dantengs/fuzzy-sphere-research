"""Read-only review probes; writes evidence only next to this script."""
import importlib.util
import json
import math
import shutil
import sys
import tempfile
from contextlib import nullcontext
import tomllib
from pathlib import Path
from hashlib import sha256

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = Path('E:/CodeXFiles/fuzzy sphere计算优化')
BLIND = ROOT / 'analysis/blind_pd_pipeline'
RELEASE = ROOT / 'analysis/Nle10_corrected_release_20261019'
SRC = ROOT / '.agent-worktrees/Tcc_v021/Tcc_v0.0.1/src'
sys.path.insert(0, str(BLIND))
sys.path.insert(0, str(RELEASE / 'code'))
from blindpd.io import SizeData
from blindpd.ope import match_states
from blindpd.ope_exact import tables_from_rows
import ope as corrected
import signed_cg


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


legacy = load_module('legacy_merge', ROOT / 'analysis/xy_ope_final_20261017/pipeline/merge_analyze.py')
report = {}
files = [SRC / f for f in ['ope3.jl', 'ope.jl', 'parity.jl', 'model.jl', 'ZhouGenerator.jl', 'so5_c2_density_phase.jl', 'pipeline.jl']]
files += [BLIND / 'blindpd' / f for f in ['ope_exact.py', 'ope.py', 'run.py', 'kk.py', 'so5.py', 'normalization.py', 'unblind.py']]
files += [RELEASE / 'code/ope.py', Path(legacy.__file__)]
files += [ROOT / 'analysis/xy_missing_submit_20261017/code' / f for f in ['xy_full_sources.jl', 'xy_half_extend.jl']]
files += [OUT.parents[1] / 'job_changes/4221_11_256c_20261020/xy_half_resume.jl']
report['source_sha256'] = {str(p): sha256(p.read_bytes()).hexdigest() for p in files}

cg_path = RELEASE / 'inputs/cg/cg_factors.json'
cg = json.loads(cg_path.read_text(encoding='utf-8'))
cert = signed_cg.load_certificates(RELEASE / 'inputs/cg/signed_cg_certificates.json', cg_path)
o3 = tomllib.loads((RELEASE / 'inputs/physics/N5/ope3.toml').read_text(encoding='utf-8'))

# Exercise both public normalization implementations on exactly the same rows.
half = pd.read_csv(RELEASE / 'inputs/half/N5/xy_blocks_raw.csv')
halfdiag = half[(half.insertion == 'singlet') & (half['rank'] == 0) & (half.X_label == half.Z_label)].iloc[0].to_dict()
halfdiag.update(X_parity_verified_exact=True, Z_parity_verified_exact=True,
                X_P_exact=int(halfdiag['X_P']), Z_P_exact=int(halfdiag['Z_P']))
old = legacy.normalize(halfdiag, o3, cg)
new = corrected.normalize(halfdiag, o3, cg, signed_cg=cert)
report['legacy_half_vacuum'] = dict(label=halfdiag['X_label'], vacuum=o3['vacuum_expectation_Os'],
    old_me=old.get('me'), new_me=new.get('me'), old_status=old['normalization_status'], new_status=new['normalization_status'])
assert np.isclose(old['me'] - new['me'], o3['vacuum_expectation_Os'])

factor = cert['entries']['14|14|14|s1_s1']['signed_factor']
row = dict(sector='s1_s1', insertion='tensorG', rank=0,
    X_label='kk_C2_5_m1', Z_label='kk_C2_5_m1', X_C2=5, Z_C2=5, me_1=factor, me_2=0,
    X_parity_verified_exact=True, Z_parity_verified_exact=True, X_P_exact=1, Z_P_exact=1)
unit_o3 = dict(o3, Z_T=1.)
old = legacy.normalize(row, unit_o3, cg)
new = corrected.normalize(row, unit_o3, cg, signed_cg=cert)
assert np.isclose(old['lambda_iso'], -1) and np.isclose(new['lambda_iso_route'], 1)
report['legacy_tensor_sign'] = dict(signed_CG=factor, old_iso=old['lambda_iso'], corrected_iso=new['lambda_iso_route'])

res = BLIND / 'results/blind_v0.3.1_20261022'
stage = pd.read_csv(res / 'ope_rows_stageB_exact.csv', low_memory=False)
partial = stage[stage.publishable.eq(True) & (stage.target_span_residual > 1e-8)]
partial.to_csv(OUT / 'published_partial_span_rows.csv', index=False)
report['blind_partial_span'] = dict(rows=len(partial),
    by_namespace=partial.namespace.value_counts().to_dict(), max_missing_norm2=float(partial.target_span_residual.max()),
    max_missing_norm=float(np.sqrt(partial.target_span_residual.max())))
curves = pd.read_csv(res / 'ope_curves.csv')
keys = ['route', 'rank', 'X_track', 'Z_track']
partial = partial.copy()
partial['route'] = partial.insertion.map({'gamma2': 'phi', 'singlet': 'S', 'tensorG': 'T'})
curve_keys = set(tuple(r) for r in curves[keys].itertuples(index=False, name=None))
report['blind_partial_span']['distinct_existing_curve_keys'] = len({tuple(r) for r in partial[keys].itertuples(index=False, name=None)} & curve_keys)
chosen = []
integer = pd.read_csv(res / 'ope_rows_integer_exact.csv', low_memory=False)
for frame, source in [(integer, 'integer_exact_blind_vectors'),
                      (stage[stage.namespace.eq('half_exact_blind_vectors')], 'half_exact_blind_vectors')]:
    eligible = frame[frame.publishable.eq(True) & np.isfinite(frame.lambda_blind)]
    for _, group in eligible.groupby(keys + ['N']):
        group = group.assign(_p=group.sector.map(lambda s: 0 if s == 's0_s0' else 2 if s == 's1_s1_ext' else 1)).sort_values('_p')
        first = group.iloc[0]
        if pd.notna(first.get('target_span_residual')) and first.target_span_residual > 1e-8:
            chosen.append(dict(first, source=source))
chosen = pd.DataFrame(chosen)
chosen.to_csv(OUT / 'selected_partial_span_rows.csv', index=False)
report['blind_partial_span']['selected_into_curve_points'] = len(chosen)
report['blind_partial_span']['selected_by_source'] = chosen.source.value_counts().to_dict()
report['blind_partial_span']['selected_curve_families'] = len(chosen[['source'] + keys].drop_duplicates())

# A scalar source O|x> can have an arbitrary component outside the saved target span.
T = np.array([[1.], [0.]])
z = np.array([math.sqrt(.96), .2])
Ox = np.array([1., 1000.])
report['partial_span_counterexample'] = dict(missing_norm2=float(1 - np.linalg.norm(T.T @ z)**2),
    computed=float((T.T @ z) @ (T.T @ Ox)), exact=float(z @ Ox),
    accepted_by_current_gate=bool(1 - np.linalg.norm(T.T @ z)**2 <= .05))

# A same-size binary modification is accepted, and the recorded input hashes stay unchanged.
with nullcontext(OUT / 'binary_fixture') as tmp:
    tmp = Path(tmp)
    tmp.mkdir(exist_ok=True)
    export = BLIND / 'inputs/kk_export_20261021/export/N5'
    physics = RELEASE / 'inputs/physics/N5'
    sd = SizeData(str(export), str(physics), 5)
    edge = sd.meta['edges'][0]
    local = tmp / 'export'
    local.mkdir(exist_ok=True)
    shutil.copy2(export / 'meta.json', local / 'meta.json')
    binary = local / edge['bin']
    binary.parent.mkdir(parents=True, exist_ok=True)
    raw = np.fromfile(export / edge['bin'], '<f8')
    original_hash = sha256(raw.tobytes()).hexdigest()
    raw[0] += .125
    raw.tofile(binary)
    altered = SizeData(str(local), str(physics), 5)
    M = altered.edge_arrays(edge['a'], edge['b'], edge['li'], edge['lf'])['M']
    assert altered.input_hashes == sd.input_hashes
    report['binary_integrity_probe'] = dict(changed_payload_accepted=True,
        metadata_input_hashes_unchanged=altered.input_hashes == sd.input_hashes,
        payload_hash_changed=sha256(binary.read_bytes()).hexdigest() != original_hash,
        resulting_M00=float(M[0, 0]), recorded_inputs=list(altered.input_hashes))

# Per-physical-level aggregation must preserve one complete source row.
rawlevels = pd.read_csv(res / 'raw_levels_classified.csv')
chimera = rawlevels[rawlevels.cls.ne('descendant') & rawlevels.parent_phys_id.notna()]
chimera.to_csv(OUT / 'aggregate_chimera_rows.csv', index=False)
report['aggregation_chimera'] = dict(count=len(chimera), examples=chimera[['N', 'rep', 'L', 'Delta', 'cls', 'classes', 'parent_phys_id']].to_dict('records'))

# The D comparison accepts mere absence from the primary subspace as descendant evidence.
oldcomp = pd.read_csv(BLIND / 'results/blind_v0.3.0_20261021_unblind/tableVI_comparison_N10.csv')
weak = oldcomp[oldcomp.paper_PD.eq('D') & oldcomp.agreement.eq('agree') & oldcomp.our_class.str.startswith('nonprimary_', na=False)]
weak.to_csv(OUT / 'unblind_D_without_family.csv', index=False)
report['unblind_D_without_family'] = dict(count=len(weak), counts=weak.our_class.value_counts().to_dict(),
    source='archived v0.3.0 comparison; no currently triggered example, latent decision-branch issue only')

# The energy matcher does not implement an ambiguity gate.
prim = pd.DataFrame([dict(N=5, C2=2, L=0, P=-1, Delta=d, phys_id=k, track_id=k)
    for d, k in [(1., 'first'), (1.0000001, 'second')]])
rr = pd.DataFrame([dict(N=5, X_C2=2, Z_C2=2, X_L=0, Z_L=0, X_P=-1, Z_P=-1,
    X_Delta=1.00000005, Z_Delta=1.00000005)])
matched = match_states(rr, prim)
report['energy_matching_ambiguity'] = matched[['X_phys_id', 'X_match', 'X_match_dDelta']].iloc[0].to_dict()

# Verify the shipped outputs against their own manifest before using them as evidence.
manifest = json.loads((res / 'MANIFEST.json').read_text())
mismatches = [f for f, h in manifest['outputs'].items() if sha256((res / f).read_bytes()).hexdigest() != h]
report['reviewed_output_manifest'] = dict(path=str(res / 'MANIFEST.json'), mismatches=mismatches)
assert not mismatches
(OUT / 'evidence.json').write_text(json.dumps(report, ensure_ascii=False, indent=2, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n', encoding='utf-8')
print(json.dumps({k: v for k, v in report.items() if k != 'source_sha256'}, ensure_ascii=False, indent=2))
