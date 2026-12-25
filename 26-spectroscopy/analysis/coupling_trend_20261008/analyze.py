"""Finite-size coupling prediction; N12 is never used to fit any model.

Fits are descriptive, not estimates of a continuum critical coupling.
Historical rounded couplings have no supplied statistical error bars.
"""
from pathlib import Path
import ast
import csv
import hashlib
import json
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = ROOT / 'analysis/so5_spectrum_extrapolation_20260925'
SELECTED = ROOT / 'zhou_v0.0.5/receipts/completion_20261008/selected_g.json'
TREE = ast.parse((OLD / 'extrapolate.py').read_text(encoding='utf-8'))
G = next(ast.literal_eval(x.value) for x in TREE.body
         if isinstance(x, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'G' for t in x.targets))
receipt = json.loads(SELECTED.read_text(encoding='utf-8'))
assert receipt['N'] == 12 and set(G) == set(range(6, 12))
actual = receipt['g']
MODELS = {
    'a+b/N': lambda n: np.column_stack((np.ones_like(n), 1/n)),
    'a+b/sqrt(N)': lambda n: np.column_stack((np.ones_like(n), 1/np.sqrt(n))),
    'a+b/N+c/N^2': lambda n: np.column_stack((np.ones_like(n), 1/n, 1/n**2)),
    'a+b*N+c*N^2': lambda n: np.column_stack((np.ones_like(n), n, n**2)),
    'a+b*N+c/N': lambda n: np.column_stack((np.ones_like(n), n, 1/n)),
}

def fit(model, ns, target):
    n = np.asarray(ns, dtype=float)
    y = np.array([G[int(i)] for i in n])
    design = MODELS[model](n)
    assert len(n) > design.shape[1], 'retain residual degrees of freedom'
    scale = np.linalg.norm(design, axis=0)
    coef_scaled, _, rank, singular = np.linalg.lstsq(design/scale, y, rcond=None)
    assert rank == design.shape[1]
    coef = coef_scaled/scale
    query = MODELS[model](np.array([target], dtype=float))[0]
    residual = y-design@coef
    weights = query @ (np.linalg.pinv(design/scale)/scale[:, None])
    predicted = float(query @ coef)
    assert abs(predicted-float(weights@y)) < 1e-12
    # A sensitivity experiment, not measured solver uncertainty or a confidence interval.
    # N6..10 supplied to four decimals; N11 is held fixed here.
    perturb_bound = float(sum(abs(w)*5e-5 for w, i in zip(weights, ns) if i <= 10))
    return dict(model=model, training_N=list(ns), target_N=target,
                coefficients=coef.tolist(), predicted=predicted,
                residual_rmse=float(np.sqrt(np.mean(residual**2))),
                residual_max_abs=float(np.max(np.abs(residual))),
                dof=len(n)-len(coef), scaled_condition=float(singular[0]/singular[-1]),
                perturbation_bound_if_each_old_g_varies_by_5e_minus_5=perturb_bound)

fits = [fit(model, range(start, 12), 12) for model in MODELS for start in (6, 7, 8)]
for row in fits:
    row['predicted_minus_observed'] = row['predicted']-actual
backtests = []
for model in MODELS:
    for target in (10, 11):
        row = fit(model, range(6, target), target)
        row['observed'] = G[target]
        row['predicted_minus_observed'] = row['predicted']-G[target]
        backtests.append(row)
scores = {model: float(np.sqrt(np.mean([r['predicted_minus_observed']**2
          for r in backtests if r['model'] == model]))) for model in MODELS}
preferred = min(scores, key=scores.get)  # Uses only historical N10/11 forecast errors.
best = next(r for r in fits if r['model'] == preferred and r['training_N'][0] == 6)
loo = []
for omit in range(6, 12):
    row = fit(preferred, [n for n in range(6, 12) if n != omit], 12)
    row['omitted_N'] = omit
    loo.append(row)
core = list(csv.DictReader((OLD/'inputs/n5_n10_core_input_snapshot.csv').open(encoding='utf-8')))
data = [{'N': n, 'g': G[n], 'stress_condition_residual':
         next(float(r['delta_stress'])-3 for r in core if int(r['nm']) == n)
         if n <= 10 else 2.4146759107779303e-6} for n in range(6, 12)]
data.append({'N': 12, 'g': actual, 'stress_condition_residual': receipt['F'],
             'role': 'held_out', 'bracket': receipt['bracket']})
deltas = [{'N': n, 'g_N_minus_g_previous': (actual if n == 12 else G[n])-G[n-1]}
          for n in range(7, 13)]
# N5 is a conditional, five-decimal reconstructed point in the historical report.
# Keep it out of primary model selection and show its influence separately.
G[5] = .86429
n5_sensitivity = fit(preferred, range(5, 12), 12)
n5_sensitivity['status'] = 'conditional N5 value from historical REPORT.md, sensitivity only'
n5_sensitivity['predicted_minus_observed'] = n5_sensitivity['predicted']-actual
del G[5]
source_paths = [OLD/'extrapolate.py', OLD/'REPORT.md',
    OLD/'inputs/n5_n10_core_input_snapshot.csv', SELECTED,
    ROOT/'.agent-worktrees/ZhouN11EPYC_v0.0.1/Zhou_v0.0.1/SO5_N11_GSTAR_FULL_2946.md',
    ROOT/'zhou_v0.0.4/cpu_ab_20261005/receipts/selected_g.toml']
out = dict(data=data, criterion='2*(E_stress-E0)/(E_J-E0)-3=0; g=V/U; U=1',
    fit_models=fits, historical_one_step_predictions=backtests,
    historical_prediction_rmse=scores, preferred_by_historical_prediction=preferred,
    preferred_full_fit=best, leave_one_out_predictions_of_N12=loo, increments=deltas,
    conditional_N5_sensitivity=n5_sensitivity,
    model_scope='empirical local finite-N trend; not a derived asymptotic law',
    uncertainty_scope='No statistical confidence interval. Rounding perturbation is a sensitivity experiment.',
    sources=[{'path': str(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()} for p in source_paths])
(HERE/'results.json').write_text(json.dumps(out, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
lines = ['Coupling trend: N12 held out of all fits', json.dumps(data, ensure_ascii=False),
         'Model | historical one-step RMSE | prediction N12 (train N6..11) | prediction - observed']
for model in MODELS:
    r = next(r for r in fits if r['model'] == model and r['training_N'][0] == 6)
    lines.append(f"{model} | {scores[model]:.9g} | {r['predicted']:.12f} | {r['predicted_minus_observed']:+.9g}")
lines += ['Preferred coefficients: '+str(best['coefficients']),
          'Preferred windows: '+str([(r['training_N'][0],r['predicted']) for r in fits if r['model']==preferred]),
          'Leave-one-out prediction range: '+str((min(r['predicted'] for r in loo),max(r['predicted'] for r in loo))),
          'Old-g rounding sensitivity bound: '+str(best['perturbation_bound_if_each_old_g_varies_by_5e_minus_5']),
          'Conditional N5..11 fit prediction: '+str(n5_sensitivity['predicted']),
          'Empirical trend only; no critical coupling or statistical confidence interval inferred.']
(HERE/'report.txt').write_text('\n'.join(lines)+'\n', encoding='utf-8')
print('\n'.join(lines))
