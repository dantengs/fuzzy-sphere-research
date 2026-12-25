"""After-any, data-only analysis of the fixed-g Delta-S campaign.

All windows are rebuilt from cumulative raw sums. Delete-one replicates remove
the same complete chain in every channel, numerator, denominator and window.
No reference spectra or fitted critical coupling enter this analysis.
"""
from __future__ import annotations

import argparse
import csv
import io
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

FOCUS9 = ('singlet_S', 'current_J', 'phi_perp', 'dphi', 'ddphi',
          'dJ', 'tensor_T', 'dT', 'phi_para')
WINDOWS = {'main': (801, 2400), 'late': (1601, 2400),
           'full': (1, 2400), 'B2': (801, 1600), 'B3': (1601, 2400)}


def task_windows(task):
    if task.get('cfg', {}).get('suite', '').endswith('_smoke'):
        stages = task.get('sweep_stages', [])
        if len(stages) != 3 or stages != [stages[0], 2*stages[0], 3*stages[0]] or stages[0] < 1:
            raise ValueError('smoke requires three equally spaced positive cumulative stages')
        a, b, c = stages
        return {'main': (a+1, c), 'late': (b+1, c), 'full': (1, c),
                'B2': (a+1, b), 'B3': (b+1, c)}
    return dict(WINDOWS)


def bare_task(task):
    return {k: v for k, v in task.items() if k not in ('fingerprint', 'operators')}


def json_safe(value):
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items() if not str(k).startswith('_')}
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, (tuple, list)):
        return [json_safe(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def jk_covariance(replicates):
    r = np.asarray(replicates, dtype=float)
    if r.ndim == 1:
        r = r[:, None]
    if r.ndim != 2 or len(r) < 2 or not np.isfinite(r).all():
        raise ValueError('need at least two finite whole-chain delete-one replicates')
    centered = r - r.mean(axis=0)
    return (len(r)-1.0)/len(r) * centered.T.dot(centered)


def estimate(value, replicates):
    reps = np.asarray(replicates, dtype=float)
    if not math.isfinite(float(value)) or reps.ndim != 1:
        raise ValueError('invalid scalar estimate')
    return {'available': True, 'mean': float(value),
            'se': float(np.sqrt(max(0., jk_covariance(reps)[0, 0]))),
            '_replicates': reps}


def unavailable(reason):
    return {'available': False, 'mean': None, 'se': None, 'reason': str(reason)}


def paired_ratio(numerator, denominator, factor=1.):
    if not numerator.get('available') or not denominator.get('available'):
        return unavailable('numerator or denominator gap unavailable')
    den = np.asarray(denominator['_replicates'])
    if denominator['mean'] <= 0 or np.any(den <= 0):
        return unavailable('nonpositive central or delete-one denominator')
    return estimate(factor*numerator['mean']/denominator['mean'],
                    factor*numerator['_replicates']/den)


def descendant_gls(gaps):
    """GLS E(desc)-E(primary)=alpha_eff*level, fixed central weights.

    alpha_eff has energy units; the reciprocal converts energies to dimensions.
    The covariance includes shared-primary and cross-channel fluctuations.
    """
    pairs = [('dphi', 'phi_perp', 1), ('ddphi', 'phi_perp', 2),
             ('dJ', 'current_J', 1), ('dT', 'tensor_T', 1)]
    if any(not gaps.get(k, {}).get('available') for a, b, _ in pairs for k in (a, b)):
        return unavailable('one or more descendant or primary gaps unavailable')
    y = np.array([gaps[a]['mean']-gaps[b]['mean'] for a, b, _ in pairs])
    reps = np.column_stack([gaps[a]['_replicates']-gaps[b]['_replicates'] for a, b, _ in pairs])
    h = np.array([level for _, _, level in pairs], dtype=float)
    cov = jk_covariance(reps)
    eig = np.linalg.eigvalsh(cov)
    rank = int(np.linalg.matrix_rank(cov))
    inv = np.linalg.pinv(cov, rcond=1.e-12)
    denom = float(h.dot(inv).dot(h))
    warnings = []
    if rank < len(h):
        warnings.append('rank-deficient descendant covariance; Moore-Penrose inverse used')
    if not math.isfinite(denom) or denom <= 0:
        # An exactly zero covariance contains no precision ordering information.
        weights = h / h.dot(h)
        warnings.append('covariance gives no GLS normalization; fixed ordinary-least-squares weights used')
    else:
        weights = inv.dot(h)/denom
    out = estimate(float(weights.dot(y)), reps.dot(weights))
    residual = y - h*out['mean']
    out.update(spacing_order=[a+'-'+b for a, b, _ in pairs], levels=h,
               spacings=y, spacing_covariance=cov, weights=weights,
               covariance_rank=rank, covariance_eigenvalues=eig,
               covariance_condition=(float(np.linalg.cond(cov)) if rank == 4 else None),
               chi2=float(residual.dot(inv).dot(residual)), dof=max(0, rank-1),
               warnings=warnings, convention='energy per descendant level; Delta=E/alpha_eff')
    if out['mean'] <= 0 or np.any(out['_replicates'] <= 0):
        out['warnings'].append('nonpositive descendant calibration; derived dimensions unavailable')
    return out


def spectral_observables(summary):
    pack = summary.get('gap_jackknife', {})
    names = pack.get('channels', [])
    values = pack.get('estimates', [])
    reps = np.asarray(pack.get('replicates', []), dtype=float)
    if len(set(names)) != len(names) or len(values) != len(names):
        raise ValueError('invalid channel labels in gap jackknife export')
    if reps.ndim != 2 or reps.shape[1] != len(names):
        raise ValueError('invalid gap jackknife matrix')
    channels = summary.get('channels', {})
    gaps, provenance = {}, {}
    for name in FOCUS9:
        ch = channels.get(name, {})
        provenance[name] = {k: v for k, v in ch.items() if
                            k in ('gap_method', 'fit_window_taus', 'fit_weights',
                                  'finite_theta_warning', 'window_min_exterior_buffer_tau',
                                  'gevp_ref_t0_tau', 'gevp_ref_td_tau', 'diff_shift_tau',
                                  'kind', 'operator_name') or
                            'warning' in k or 'condition' in k}
        provenance[name].setdefault('gap_method', 'scalar_fixed_window' if ch.get('gap') is not None else None)
        if 'C_matrix' in ch and ch.get('gevp_ref_t0_tau') is not None:
            matrix = np.asarray(ch['C_matrix'], dtype=float)
            times = np.asarray(ch.get('taus', []), dtype=float)
            if matrix.ndim == 3 and len(times) == len(matrix):
                idx = int(np.argmin(abs(times-float(ch['gevp_ref_t0_tau']))))
                metric = (matrix[idx]+matrix[idx].T)/2
                eigenvalues = np.linalg.eigvalsh(metric)
                provenance[name]['raw_metric_diagnostic'] = {
                    'tau': float(times[idx]), 'eigenvalues': eigenvalues,
                    'condition_number': float(np.linalg.cond(metric)),
                    'positive_definite': bool(np.all(eigenvalues > 0)),
                    'scope': 'raw connected matrix; a selected projected GEVP can use a smaller subspace'}
        if name not in names or ch.get('gap') is None:
            gaps[name] = unavailable('selected gap or its paired jackknife is unavailable')
            continue
        i = names.index(name)
        if not np.isclose(float(ch['gap']), float(values[i]), rtol=1e-12, atol=1e-14):
            raise ValueError('selected gap and jackknife central value differ for '+name)
        try:
            gaps[name] = estimate(values[i], reps[:, i])
            if values[i] <= 0:
                gaps[name] = unavailable('nonpositive selected gap')
        except ValueError as exc:
            gaps[name] = unavailable(exc)
    obs = {'E_'+k: v for k, v in gaps.items()}
    obs['E_S'], obs['E_J'] = gaps['singlet_S'], gaps['current_J']
    obs['DeltaS_J'] = paired_ratio(gaps['singlet_S'], gaps['current_J'], 2.)
    obs['DeltaPhi_J'] = paired_ratio(gaps['phi_perp'], gaps['current_J'], 2.)
    obs['DeltaPhi_para_J'] = paired_ratio(gaps['phi_para'], gaps['current_J'], 2.)
    obs['DeltaT_J'] = paired_ratio(gaps['tensor_T'], gaps['current_J'], 2.)
    alpha = descendant_gls(gaps)
    obs['alpha_eff'] = alpha
    for label, source in [('DeltaS_desc', 'singlet_S'), ('DeltaPhi_desc', 'phi_perp'),
                          ('DeltaT_desc', 'tensor_T'), ('DeltaJ_desc', 'current_J')]:
        obs[label] = paired_ratio(gaps[source], alpha)
    return obs, provenance


def paired_drift(later, earlier):
    """Paired B3-B2 (or another ordered pair); never quadrature of errors."""
    out = {}
    for key in sorted(set(later) | set(earlier)):
        a, b = later.get(key, {}), earlier.get(key, {})
        if not a.get('available') or not b.get('available'):
            out[key] = unavailable('observable unavailable in one or both paired windows')
            continue
        if np.shape(a['_replicates']) != np.shape(b['_replicates']):
            raise ValueError('paired window chain counts differ')
        item = estimate(a['mean']-b['mean'], a['_replicates']-b['_replicates'])
        item.update(z_paired=item['mean']/item['se'] if item['se'] > 0 else None,
                    se_diff_paired=item['se'], diff=item['mean'],
                    reason=None if item['se'] > 0 else 'zero paired standard error')
        out[key] = item
    return out


def analyze_window(stages, task, start, end):
    needed = [end] + ([start-1] if start > 1 else [])
    if any(k not in stages for k in needed):
        raise ValueError('missing cumulative endpoints '+str(needed))
    from cluster.delta_s_chain_data import subtract_cumulative
    from cluster.fss_step1_windows import summarize_window
    from cluster.delta_s_design import operators
    hi, low = stages[end], stages.get(start-1)
    data = subtract_cumulative(hi['correlator_cumulative'],
                               low['correlator_cumulative'] if low else None)
    engine = task.get('cfg', task.get('config', {})).get('engine', 'cpp')
    if engine == 'python':
        from so5_sphere_qmc.correlators import summarize_correlators
        summary = summarize_correlators(data, calibration_diagnostics=True, return_jackknife=True)
    else:
        from cpp_cpu.wrapper import summarize_plan_correlators
        summary = summarize_plan_correlators(data, operators(int(task['n'])),
                                            calibration_diagnostics=True, return_jackknife=True)
    obs, provenance = spectral_observables(summary)
    fss = summarize_window({k: v['result'] for k, v in stages.items()}, int(task['n']), start, end)
    chain_ids = data.get('chain_ids')
    if chain_ids is None or len(chain_ids) != fss['n_chains']:
        raise ValueError('missing or inconsistent whole-chain identity between spectra and FSS')
    for k, v in fss['obs'].items():
        obs[k] = dict(v)
        if v.get('available') and k in fss['loo']:
            obs[k]['_replicates'] = fss['loo'][k]
    arel = obs['A_rel']
    projection = {'threshold': .01, 'observable': 'A_rel',
                  'passed': bool(arel.get('available') and abs(arel['mean']) < .01),
                  'criterion': 'abs(pooled A_rel) < 0.01; uncertainty also reported',
                  'mean': arel.get('mean'), 'se': arel.get('se')}
    warnings = []
    if engine == 'python':
        warnings.append('Python smoke uses built-in channels; it does not validate full nine-channel production coverage')
    if not projection['passed']:
        warnings.append('A_rel projection gate failed or unavailable')
    warnings.extend(obs['alpha_eff'].get('warnings', []))
    for k, p in provenance.items():
        if p.get('finite_theta_warning'):
            warnings.append(k+': finite-Theta fit warning')
        if not obs['E_'+k]['available']:
            warnings.append(k+': selected gap unavailable')
        metric = p.get('raw_metric_diagnostic')
        if metric and (not metric['positive_definite'] or metric['condition_number'] > 1.e12):
            warnings.append(k+': raw connected GEVP metric is indefinite or ill-conditioned; inspect selected method')
    if summary.get('legacy_anchor_avg_vev_warning'):
        warnings.append('legacy anchor-averaged disconnected subtraction was used')
    return {'start': start, 'end': end, 'n_chains': fss['n_chains'],
            'chain_ids': chain_ids, 'observables': obs, 'gap_provenance': provenance,
            'projection_gate': projection, 'warnings': warnings,
            'gap_covariance': summary.get('gap_covariance'),
            'available': True}


def _read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def analyze_campaign(out_dir):
    from cluster.run_cpp_delta_s_scan import guard_output
    out_dir = guard_output(out_dir)
    errors, expected, manifests, stage_paths = [], {}, {}, {}
    plan_path = out_dir/'delta_s_plan.json'
    if plan_path.exists():
        try:
            plan = _read(plan_path)
            tasks = plan if isinstance(plan, list) else plan.get('tasks', plan.get('specs', []))
            for task in tasks:
                expected[task['task_id']] = bare_task(task)
        except Exception as exc:
            errors.append('plan: '+str(exc))
    for path in sorted(out_dir.glob('scan_manifest_*.json')):
        try:
            manifest = _read(path)
            tid = manifest.get('task_id', manifest.get('task', {}).get('task_id'))
            if not tid:
                raise ValueError('missing task_id')
            manifests[tid] = manifest
            expected.setdefault(tid, bare_task(manifest.get('task', {'task_id': tid})))
        except Exception as exc:
            errors.append(path.name+': '+str(exc))
    for path in sorted(out_dir.glob('*_cum*.json')):
        tid = path.name.rsplit('_cum', 1)[0]
        stage_paths.setdefault(tid, []).append(path)
        expected.setdefault(tid, {'task_id': tid})
    rows = []
    for tid, spec in sorted(expected.items()):
        stages, row_errors, task = {}, [], spec
        fingerprint = manifests.get(tid, {}).get('fingerprint')
        file_hashes = {v['path']: v['sha256'] for v in manifests.get(tid, {}).get('stage_files', [])
                       if isinstance(v, dict) and 'path' in v and 'sha256' in v}
        for path in stage_paths.get(tid, []):
            try:
                from cluster.run_cpp_delta_s_scan import task_fingerprint, validate_stage
                if path.name in file_hashes and hashlib.sha256(path.read_bytes()).hexdigest() != file_hashes[path.name]:
                    raise ValueError('stage file SHA256 differs from manifest')
                stage = _read(path)
                current_task = bare_task(stage['task'])
                if current_task['task_id'] != tid:
                    raise ValueError('task identity differs from filename')
                if 'n' in task and current_task != task:
                    raise ValueError('task configuration differs between plan/manifest/stages')
                task = current_task
                if fingerprint is None:
                    fingerprint = task_fingerprint(task)
                if fingerprint != task_fingerprint(task):
                    raise ValueError('inconsistent task fingerprint')
                end = int(stage['completed_sweeps'])
                validate_stage(stage, task, end)
                if end in stages:
                    raise ValueError('duplicate cumulative endpoint')
                if int(path.stem.rsplit('_cum', 1)[1]) != end:
                    raise ValueError('cumulative endpoint differs from filename')
                stages[end] = stage
            except Exception as exc:
                row_errors.append(path.name+': '+str(exc))
        windows = {}
        try:
            selected_windows = task_windows(task)
        except ValueError as exc:
            selected_windows = WINDOWS
            row_errors.append(str(exc))
        for name, (start, end) in selected_windows.items():
            try:
                windows[name] = analyze_window(stages, task, start, end)
            except Exception as exc:
                windows[name] = {'available': False, 'start': start, 'end': end, 'reason': str(exc)}
        drift = {}
        for label, a, b in [('B3_minus_B2', 'B3', 'B2'), ('late_minus_full', 'late', 'full')]:
            if windows[a]['available'] and windows[b]['available']:
                if windows[a]['chain_ids'] != windows[b]['chain_ids']:
                    row_errors.append(label+': chain identity/order mismatch')
                else:
                    drift[label] = paired_drift(windows[a]['observables'], windows[b]['observables'])
        manifest = manifests.get(tid, {})
        failures = manifest.get('failures', [])
        endpoints = sorted({end for _, end in selected_windows.values()} |
                           {start-1 for start, _ in selected_windows.values() if start > 1})
        missing = [s for s in endpoints if s not in stages]
        main_window = windows['main']
        valid = (not row_errors and not missing and main_window['available'] and
                 all(w['available'] for w in windows.values()) and
                 main_window['projection_gate']['passed'] and
                 all(main_window['observables'][k].get('available')
                     for k in ('E_S', 'E_J', 'DeltaS_J', 'alpha_eff', 'DeltaS_desc')))
        failed = manifest.get('status') == 'failed'
        status = 'failed' if failed else ('missing' if missing else ('valid' if valid else 'invalid'))
        rows.append({'task_id': tid, 'n': task.get('n'), 'g': task.get('g'),
                     'status': status, 'missing_stages': missing, 'errors': row_errors,
                     'run_failures': failures, 'fingerprint': fingerprint,
                     'test_only': task.get('cfg', {}).get('suite', '').endswith('_smoke'),
                     'windows': windows, 'paired_drift': drift})
    counts = {'expected': len(rows)}
    counts.update({k: sum(r['status'] == k for r in rows) for k in ('valid', 'invalid', 'missing', 'failed')})
    trajectories = {}
    for row in rows:
        trajectories.setdefault(str(row['g']), []).append(row['task_id'])
    by_id = {r['task_id']: r for r in rows}
    for ids in trajectories.values():
        ids.sort(key=lambda tid: by_id[tid]['n'] if by_id[tid]['n'] is not None else -1)
    return {'schema': 1, 'analysis': 'fixed-g N trajectories; no critical-coupling fit',
            'uncertainty': 'paired nonlinear delete-one whole-chain jackknife; fixed central GLS weights',
            'limitations': [
                'Lowest resolved gap within the V0/V2/V4 operator subspace is not proof of the globally lowest singlet.',
                'At arbitrary fixed g, calibrated energy ratios are effective finite-size dimensions; conformal invariance is not assumed proven.',
                'Jackknife errors are conditional on selected fit/GEVP strategies and do not cover all window-selection systematics.',
                'fss_lmax=2 supplies midpoint ratios and Binder; truncated real-space diagnostics are not used to identify a conformal point.',
                'Geometry bounds and A_rel alone do not certify thermalization, spectral plateaus or native numerical stability.'],
            'windows': WINDOWS, 'counts': counts, 'errors': errors, 'tasks': rows,
            'fixed_g_trajectories': trajectories,
            'all_valid': bool(rows) and not errors and counts['valid'] == len(rows)}


def _atomic_text(path, text):
    name = None
    try:
        with tempfile.NamedTemporaryFile('w', encoding='utf-8', newline='\n',
                dir=str(path.parent), prefix=path.name+'.', suffix='.tmp', delete=False) as stream:
            name = stream.name
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, path)
    finally:
        if name and os.path.exists(name):
            os.unlink(name)


def write_report(report, out_dir):
    from cluster.run_cpp_delta_s_scan import guard_output
    out_dir = guard_output(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    clean = json_safe(report)
    _atomic_text(out_dir/'delta_s_scan_report.json', json.dumps(clean, indent=2, allow_nan=False)+'\n')
    columns = ['task_id', 'n', 'g', 'status', 'window', 'observable', 'available',
               'mean', 'se', 'diff', 'se_diff_paired', 'z_paired', 'reason']
    with io.StringIO(newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for task in clean['tasks']:
            base = {k: task[k] for k in ('task_id', 'n', 'g', 'status')}
            for window, data in task['windows'].items():
                observations = data.get('observables') or {'window': unavailable(data.get('reason', 'unavailable'))}
                for name, obs in observations.items():
                    writer.writerow(dict(base, window=window, observable=name,
                                         **{k: obs.get(k) for k in ('available', 'mean', 'se', 'reason')}))
            for comparison, observations in task['paired_drift'].items():
                for name, obs in observations.items():
                    writer.writerow(dict(base, window=comparison, observable=name,
                        **{k: obs.get(k) for k in ('available', 'mean', 'se', 'diff',
                                                  'se_diff_paired', 'z_paired', 'reason')}))
        _atomic_text(out_dir/'delta_s_scan_report.csv', handle.getvalue())
    def fmt(obs):
        if not obs or not obs.get('available'):
            return 'unavailable'
        return f"{obs['mean']:.7g} ± {obs['se']:.3g}"
    lines = ['# Fixed-g Delta-S scan', '', clean['analysis'], '', clean['uncertainty'], '',
             'Counts: '+', '.join(f'{k}={v}' for k, v in clean['counts'].items()), '',
             'Production main: 801..2400; late: 1601..2400; full: 1..2400. Test-only smoke uses its declared three equal blocks. B3-B2 uses paired chains.',
             'Projection gate: abs(A_rel) < 0.01. alpha_eff is energy per descendant level.', '']
    for g, ids in clean['fixed_g_trajectories'].items():
        lines += ['## Fixed g = '+g, '', '| N | Task | Status | ΔS (J) | α_eff | ΔS (desc) | A_rel |',
                  '|---:|---|---|---|---|---|---|']
        for tid in ids:
            task = next(t for t in clean['tasks'] if t['task_id'] == tid)
            obs = task['windows']['main'].get('observables', {})
            lines.append('| '+ ' | '.join([str(task['n']), tid, task['status']] +
                         [fmt(obs.get(k)) for k in ('DeltaS_J', 'alpha_eff', 'DeltaS_desc', 'A_rel')])+' |')
        lines += ['']
    for task in clean['tasks']:
        lines += ['## '+task['task_id'], '']
        for name, window in task['windows'].items():
            if not window['available']:
                lines.append('- '+name+': '+window['reason'])
            else:
                obs = window['observables']
                lines.append('- '+name+': ΔS(J) '+fmt(obs['DeltaS_J'])+'; ΔS(desc) '+fmt(obs['DeltaS_desc']))
                lines.extend('  - '+w for w in window['warnings'])
        drift = task['paired_drift'].get('B3_minus_B2', {}).get('DeltaS_J', {})
        lines.append('- Paired B3−B2 ΔS(J): '+fmt(drift)+'; z='+str(drift.get('z_paired')))
        lines.extend('- '+err for err in task['errors'])
        lines += ['']
    lines.extend('- '+error for error in clean['errors'])
    _atomic_text(out_dir/'delta_s_scan_report.md', '\n'.join(lines)+'\n')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir', required=True, type=Path)
    args = parser.parse_args(argv)
    from cluster.run_cpp_delta_s_scan import guard_output
    try:
        args.out_dir = guard_output(args.out_dir)
    except ValueError as exc:
        parser.error(str(exc))
    try:
        report = analyze_campaign(args.out_dir)
    except Exception as exc:
        report = {'schema': 1, 'analysis': 'fixed-g N trajectories; analysis failed',
                  'uncertainty': 'unavailable', 'counts': {'expected': 0, 'valid': 0},
                  'tasks': [], 'fixed_g_trajectories': {}, 'errors': [str(exc)], 'all_valid': False}
    write_report(report, args.out_dir)
    print(json.dumps({'all_valid': report['all_valid'], 'counts': report['counts']}))
    return 0 if report['all_valid'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
