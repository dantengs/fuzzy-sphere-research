"""Independent arithmetic/coverage replay of the scan's TOML receipts.

Does not recompute H actions from eigenvectors. Pass a completed smoke or scan
directory, then optionally a JSON output path. No implementation imports.
"""
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys
import tomllib


def audit(root):
    hashes = {}
    checks = 0

    def read(path):
        raw = path.read_bytes()
        hashes[str(path.resolve())] = hashlib.sha256(raw).hexdigest()
        return tomllib.loads(raw.decode())

    def require(test, message):
        nonlocal checks
        checks += 1
        if not test:
            raise AssertionError(message)

    def close(a, b, message, tol=1e-11):
        require(math.isfinite(a) and math.isfinite(b) and abs(a-b) <= tol * max(1, abs(a), abs(b)), message)

    identity = read(root / 'identity.toml')
    settings = read(root / 'performance_settings.toml')
    source = Path(__file__).parent
    for key, name in [('controller', 'locked_g_scan.jl'), ('performance', 'performance.jl')]:
        require(identity['sources'][key] == hashlib.sha256((source/name).read_bytes()).hexdigest(), f'{name} differs from tested source')
    require(identity['sources']['performance_settings'] == hashes[str((root/'performance_settings.toml').resolve())], 'Settings hash mismatch')

    worst_error = 0.0
    samples_count = 0

    def medians(summary, samples, candidates, repetitions):
        nonlocal worst_error, samples_count
        require(len(samples) == len(candidates)*repetitions, 'Sample count mismatch')
        require({r['threads'] for r in summary} == set(candidates), 'Summary candidates mismatch')
        for n in candidates:
            rows = [r for r in samples if r['threads'] == n]
            require(sorted(r['pass'] for r in rows) == list(range(1, repetitions+1)), 'Missing benchmark pass')
            for r in rows:
                require(r['order'] == ('forward' if r['pass'] % 2 else 'reverse'), 'Benchmark ordering label')
                require(math.isfinite(r['scaled_error']) and 0 <= r['scaled_error'] <= 1e-10, 'Full-output error gate')
                close(r['scaled_error'], r['full_error_norm']/max(r['reference_norm'],1), 'Error scaling')
                require(r['wall_seconds'] > 0 and r['process_cpu_seconds'] >= 0, 'Invalid timing')
                close(r['busy_cores'], r['process_cpu_seconds']/r['wall_seconds'], 'CPU/wall ratio')
                close(r['selected_utilization_fraction'], r['busy_cores']/n, 'Requested-worker CPU fraction')
                if r['exclusive_physical_cores'] > 0:
                    close(r['exclusive_utilization_fraction'], r['busy_cores']/r['exclusive_physical_cores'], 'Exclusive-core CPU fraction')
                worst_error = max(worst_error, r['scaled_error']); samples_count += 1
            value = statistics.median(r['wall_seconds'] for r in rows)
            close(next(r['median_wall_seconds'] for r in summary if r['threads'] == n), value, 'Median time replay')
        return {n:statistics.median(r['wall_seconds'] for r in samples if r['threads']==n) for n in candidates}

    def select(scores):
        fastest = min(scores.values())
        return min(n for n, time in scores.items() if time <= 1.05*fastest)

    build = read(root/'perf_build.toml')
    require(build['status'] == 'passed', 'Build benchmark not passed')
    ns = {n:0.0 for n in build['candidates']}; bs = ns.copy()
    for group in build['groups']:
        require(group['source_columns'] == min(64,group['full_state_shape'][1]), 'Representative width contract')
        for key, target in [('native',ns),('blas',bs)]:
            values = medians(group[key+'_summary'],group[key+'_samples'],build['candidates'],build['repetitions'])
            for n,v in values.items(): target[n] += v
    require(build['selected_native_threads'] == select(ns) == settings['build_native_threads'], 'Native thread selection')
    require(build['selected_blas_threads'] == select(bs) == settings['build_blas_threads'], 'BLAS thread selection')
    for role in ('ground','current','stress'):
        action = read(root/f'perf_action_{role}.toml')
        require(action['status'] == 'passed', 'Action benchmark not passed')
        hm = medians(action['H_summary'], action['H_samples'], action['candidates'], action['repetitions'])
        cm = medians(action['C_summary'], action['C_samples'], action['candidates'], action['repetitions'])
        close(action['H_weight'],.9,'H score weight'); close(action['C_weight'],.1,'C score weight')
        scores = {n:.9*hm[n]+.1*cm[n] for n in hm}
        w = select(scores)
        require(w == action['selected_workers'] == settings['action_workers'][role], 'H/C weighted thread selection')
        close(action['H_selected_seconds'],hm[w],'Selected H time'); close(action['C_selected_seconds'],cm[w],'Selected C time')
        require(action['H_individual_workers']==select(hm) and action['C_individual_workers']==select(cm), 'Individual selections')

    largest_h = largest_c = largest_orth = f_error = 0.0
    points = []
    for path in sorted((root/'points').glob('*/*/point.toml')):
        p = read(path); points.append(p)
        require(p['source_fingerprint'] == identity['fingerprint'], 'Point identity mismatch')
        t=p['targets']; e0,ej,et=(t[x]['energy'] for x in ('ground','current','stress'))
        require(ej>e0,'Current gap not positive')
        f=2*(et-e0)/(ej-e0)-3; close(f,p['F'],'Objective replay'); f_error=max(f_error,abs(f-p['F']))
        for role,c2 in [('ground',0),('current',3),('stress',0)]:
            r=t[role]; n=r['returned']; j=r['selected_index']-1
            require(n>=r['requested'] and r['reported_converged']>=r['requested'], 'Solver count gate')
            require(len(r['energies'])==len(r['H_residuals'])==len(r['c2_values'])==len(r['c2_residuals'])==n, 'Window lengths')
            require(r['energies']==sorted(r['energies']), 'Energy sorting')
            require(all(math.isfinite(x) and x<=1e-7 for x in r['H_residuals']), 'Absolute H residual gate')
            require(0<=r['orthogonality_frobenius']<=1e-7, 'Orthogonality gate')
            require(all(r['c2_residuals'][i]<=1e-6 and abs(r['c2_values'][i]-round(r['c2_values'][i]))<=1e-5 for i in range(j+1)), 'Lower C2 state unresolved')
            require(abs(r['c2']-c2)<=1e-5 and r['absolute_c2_residual']<=1e-6, 'Anchor Casimir')
            ids=[i for i in range(n) if abs(r['c2_values'][i]-c2)<=1e-5 and r['c2_residuals'][i]<=1e-6]
            require(ids and j==ids[0], 'Not lowest target-C2 role')
            close(r['energy'],r['energies'][j],'Anchor energy index')
            require(n==r['dimension'] or (j<n-1 and r['boundary_gap']>1e-6), 'Window boundary/anchor guard')
            require(r['warmstart'] is False,'Full-block random seed contract')
            require(r['action_workers']==settings['action_workers'][role], 'Solve action workers')
            require(r['H_callback_calls']==r['numops']>0,'Actual/reported H callbacks')
            require(0<=r['H_callback_seconds']<=r['eigsolve_wall_seconds']+1e-6,'Callback timing bounds')
            close(r['eigsolve_noncallback_seconds'],max(0,r['eigsolve_wall_seconds']-r['H_callback_seconds']),'Solver overhead accounting')
            largest_h=max(largest_h,max(r['H_residuals'])); largest_c=max(largest_c,r['absolute_c2_residual']); largest_orth=max(largest_orth,r['orthogonality_frobenius'])
    require(bool(points), 'No point receipts')
    stages=read(root/'perf_stages.toml')['stages']
    for s in stages:
        require(s['status']=='completed', 'Incomplete performance stage')
        if s['label'].startswith(('eig_','validate_H_','validate_C2_')):
            role=next(x for x in ('ground','current','stress') if f'_{x}_' in s['label'])
            require(s['native_threads']==settings['action_workers'][role] and s['blas_threads']==1, 'Stage worker label mismatch')
    if (root/'smoke.toml').exists():
        smoke=read(root/'smoke.toml')
        require(smoke['status']=='passed' and min(smoke['overlaps_distinct_g'].values())>=.95,'Smoke continuity')
    if (root/'selected_g.toml').exists():
        final=read(root/'selected_g.toml'); gs=sorted({p['g'] for p in points if p['solver']=='locked'})
        require(.85<=final['bracket'][0]<=final['g']<=final['bracket'][1]<=1.08,'Final selected point outside bracket/bounds')
        require(abs(final['F'])<=1e-5 and final['bracket_width']<=1e-4 and len(gs)<=16,'Final root tolerances/budget')
        close(final['bracket_width'],final['bracket'][1]-final['bracket'][0],'Bracket width')
        require(final['neighbor_g'] != final['g'] and abs(final['neighbor_g']-final['g']) <= min(abs(g-final['g']) for g in gs if g!=final['g'])+1e-14,'Not nearest distinct g')
        require(min(final['overlaps_distinct_g'].values())>=.95,'Final continuity')
        require(any(p['tag']=='ordinary_final' and p['g']==final['g'] for p in points),'Missing fresh ordinary final')
    return dict(status='PASS_recorded_numerics_and_independent_thread_selection_replay',checks=checks,
        point_receipts=len(points),benchmark_samples=samples_count,max_full_output_scaled_error=worst_error,
        maximum_recorded_H_residual=largest_h,maximum_recorded_anchor_C2_residual=largest_c,
        maximum_recorded_orthogonality=largest_orth,recomputed_F_error=f_error,
        selected_build_native=settings['build_native_threads'],selected_build_BLAS=settings['build_blas_threads'],
        selected_actions=settings['action_workers'],input_sha256=hashes,
        limitations='Replay of recorded H/C residuals and overlaps, not a separate operator/eigenvector calculation; representative construction probe is not an end-to-end speedup.')


if __name__=='__main__':
    result=audit(Path(sys.argv[1]))
    result['reviewer_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='input_sha256'},indent=2))
