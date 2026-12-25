"""Summarize frozen N8/N10 KK ABBA receipts; never launch, poll or extrapolate N12."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics
import tomllib

HARNESS = '06570c20773e79d66774b79b94ca80a6f71023f61347c1a20d0152d531362de3'
VERIFIER = '6f5136dfa4c6598aec49237285b8153c824a2dd5dba59d0ab87f1a9eb2784ca2'
CATEGORIES = ('terms_generation', 'BuildSegOperators', 'BuildCompOperator', 'action', 'projection', 'Gramdot')
GAMMA_PHASES = ('Gamma0_terms', 'Gamma0_BuildSegOperators', 'Gamma0_BuildCompOperator', 'Gamma0_actions', 'Gamma0_projection')
CORE = 'matched_core_total'
INCLUSIVE = 'matched_core_plus_cleanup_GC'
PHYSICS_KEYS = ('N', 'g', 'package_sha', 'comp_sha', 'segment_sha', 'basis_sha', 'source_run_sha', 'julia_version', 'julia_threads', 'random_count', 'script_sha', 'generator_sha', 'projection_targets', 'architecture')
POLICY_KEYS = ('native_threads', 'blas_threads', 'action_threads')
HOST_KEYS = ('cpu_name', 'machine', 'blas_config')


def need(condition, text):
    if not condition:
        raise ValueError(text)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def read(path):
    s = Path(path).read_text(encoding='utf-8-sig')
    return tomllib.loads(s) if Path(path).suffix == '.toml' else json.loads(s)


def close(a, b, label):
    need(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12), 'Receipt timing mismatch: ' + label)


def aggregate(rows, pool, whole):
    w = sum(x['wall_seconds'] for x in rows)
    c = sum(x['cpu_seconds'] for x in rows)
    cores = c / w if w else 0.
    return dict(wall_seconds=w, cpu_seconds=c, average_busy_cores=cores,
                percent_of_pool=100 * cores / pool, percent_of_whole_node=100 * cores / whole,
                cumulative_allocated_bytes=sum(x['allocated_bytes'] for x in rows),
                instrumented_gc_seconds=sum(x['gc_seconds'] for x in rows))


def pass_metrics(rows, tag, pool, whole):
    ps = [p for p in rows if p['label'].startswith(tag + '_')]
    selection = {cat: [p for p in ps if cat in p['label'] and 'cross_random' not in p['label'] and 'validation' not in p['label']] for cat in CATEGORIES}
    core_rows = [p for selected in selection.values() for p in selected]
    need(len({p['label'] for p in core_rows}) == len(core_rows), 'Overlapping core categories')
    gc = [p for p in ps if p['label'].endswith('_GC')]
    cats = {k: aggregate(v, pool, whole) for k, v in selection.items()}
    cats[CORE] = aggregate(core_rows, pool, whole)
    cats['explicit_cleanup_GC'] = aggregate(gc, pool, whole)
    cats[INCLUSIVE] = aggregate(core_rows + gc, pool, whole)
    denom = cats[CORE]['wall_seconds']
    need(denom > 0, 'Empty matched core')
    for k in CATEGORIES:
        cats[k]['percent_matched_core_wall'] = 100 * cats[k]['wall_seconds'] / denom
    return cats


def gamma0_metrics(rows, ope, pool, whole):
    selected = {label: [p for p in rows if p['label'] == label] for label in GAMMA_PHASES}
    present = any(selected.values())
    if present:
        need(all(len(v) == 1 for v in selected.values()), 'Partial Gamma0 diagnostic phase coverage')
        need(len(ope.get('selected_original_indices', [])) == 4, 'Gamma0 diagnostic must identify four anchor states')
    return dict(status='measured_four_anchor_validation' if present else 'not_measured',
                OPE_status=ope.get('status','passed_saved_physical_anchors'),
                anchor_count=len(ope.get('selected_original_indices',[])) if present else None,
                selected_original_indices=ope.get('selected_original_indices',[]) if present else [],
                source_payload_sha=ope.get('source_payload_sha') if present else None,
                categories={label: aggregate(v,pool,whole) for label,v in selected.items()} if present else {},
                total=aggregate([p for v in selected.values() for p in v],pool,whole) if present else None,
                scope='Single Gamma0 validation on four physical anchor states per process. Excludes export/source checks and is separate from KK matched totals/policy ranking. Not the full production16-channel OPE workflow.')


def trial(path, whole, require_affinity=True):
    path = Path(path)
    i, r = read(path / 'identity.toml'), read(path / 'result.toml')
    need(i['script_sha'] == HARNESS, 'Unfrozen harness identity')
    need(r['status'] == 'passed_internal_gates', 'Failed trial')
    rows = r['phases']
    need(len({x['label'] for x in rows}) == len(rows), 'Duplicate phase labels')
    for p in rows:
        for k in ('wall_seconds', 'cpu_seconds', 'allocated_bytes', 'gc_seconds'):
            need(math.isfinite(p[k]) and p[k] >= 0, 'Invalid phase counter ' + k)
    affinity = None
    log = path.with_suffix('.log')
    hashes = {f: sha(path / f) for f in ('identity.toml', 'result.toml')}
    if log.exists():
        lines = [line[len('BENCH_AFFINITY '):] for line in log.read_text(encoding='utf-8', errors='replace').splitlines() if line.startswith('BENCH_AFFINITY ')]
        if lines:
            need(len(lines) == 1, 'Multiple affinity records')
            affinity = json.loads(lines[0]); hashes['trial.log'] = sha(log)
    if require_affinity:
        need(affinity is not None, 'Missing observed BENCH_AFFINITY in ' + str(log))
        need(i['julia_threads'] == affinity['pool_physical_cores'] == 64, 'Not matched 64 physical cores')
        need(affinity['available_physical_cores'] == whole, 'Whole-node denominator disagrees with observed allocation')
        need(len(affinity['cpus']) == len(set(affinity['cpus'])) == 64, 'Invalid affinity CPU list')
        need(len(affinity['sockets']) == len(affinity['numa_groups']) == 2, 'Unexpected socket/NUMA topology; require new comparison policy')
    for tag in ('cold', 'warm'):
        expected = 2 if i['mode'] == 'shared' else 4
        need(r['passes'][tag]['SG_build_calls'] == expected and r['passes'][tag]['composite_build_calls'] == 4, 'Unexpected constructor count')
    hwm = [p['hwm_after_kib'] for p in rows if p['hwm_after_kib'] >= 0]
    return dict(path=str(path.resolve()), identity=i, hashes=hashes, affinity=affinity,
                maximum_recorded_process_HWM_GiB=max(hwm) / 2**20 if hwm else None,
                metrics={tag: pass_metrics(rows, tag, i['julia_threads'], whole) for tag in ('cold', 'warm')},
                Gamma0_diagnostic=gamma0_metrics(rows,r['OPE'],i['julia_threads'],whole),
                all_instrumented_phases=aggregate(rows, i['julia_threads'], whole),
                OPE_status=r['OPE'].get('status', 'passed_saved_physical_anchors'))


def compatible(a, b, keys):
    for key in keys:
        need(a['identity'][key] == b['identity'][key], 'Unmatched identity: ' + key)


def case(directory, whole, require_affinity=True, paths=None, receipt_path=None):
    directory = Path(directory)
    receipt_path = Path(receipt_path) if receipt_path else directory / 'ABBA.json'
    proof = read(receipt_path)
    need(proof['status'] == 'passed_full_array_SG_sharing_ABBA', 'ABBA verifier not passed')
    paths = paths or {k: directory / k for k in ('A1', 'B1', 'B2', 'A2')}
    runs = {k: trial(v, whole, require_affinity) for k, v in paths.items()}
    need([runs[k]['identity']['mode'] for k in ('A1', 'B1', 'B2', 'A2')] == ['baseline', 'shared', 'shared', 'baseline'], 'ABBA modes')
    need(proof['input_identity'] == runs['A1']['identity'], 'ABBA input identity not current trial')
    for r in runs.values():
        compatible(runs['A1'], r, PHYSICS_KEYS + POLICY_KEYS + HOST_KEYS)
        if require_affinity:
            need(r['affinity'] == runs['A1']['affinity'], 'A/B affinity changed')
    for pair, a, b in (('forward', 'A1', 'B1'), ('reverse', 'A2', 'B2')):
        need(proof[pair]['maximum_full_array_scaled_error'] <= 1e-10, 'Unacceptable array comparison')
        for tag in ('cold', 'warm'):
            for cat, record in proof[pair]['timings'][tag].items():
                close(record['baseline_wall'], runs[a]['metrics'][tag][cat]['wall_seconds'], pair + tag + cat)
                close(record['shared_wall'], runs[b]['metrics'][tag][cat]['wall_seconds'], pair + tag + cat)
    stats = {}
    for tag in ('cold', 'warm'):
        stats[tag] = {}
        for cat in CATEGORIES + ('explicit_cleanup_GC', CORE, INCLUSIVE):
            va = [runs[k]['metrics'][tag][cat]['wall_seconds'] for k in ('A1', 'A2')]
            vb = [runs[k]['metrics'][tag][cat]['wall_seconds'] for k in ('B1', 'B2')]
            pairs = [dict(baseline_seconds=a, shared_seconds=b, saved_seconds=a-b, speedup=a/b if b else None, wall_reduction_percent=100*(1-b/a) if a else None) for a, b in zip(va, vb)]
            ma, mb = statistics.median(va), statistics.median(vb)
            stats[tag][cat] = dict(baseline_seconds=va, shared_seconds=vb, baseline_median_seconds=ma, shared_median_seconds=mb,
                                  ratio_of_median_walls=ma/mb if mb else None, pairs=pairs,
                                  both_pairs_faster=all(p['saved_seconds'] > 0 for p in pairs),
                                  pair_speedup_spread=abs(pairs[0]['speedup']-pairs[1]['speedup']) if all(p['speedup'] is not None for p in pairs) else None)
    return dict(N=proof['N'], g=proof['g'], proof_sha256=sha(receipt_path), trials=runs, comparisons=stats,
                performance_eligible=require_affinity and proof['N'] in (8, 10),
                proof_scope='Consumes frozen full-array verifier PASS and replays timing/identity arithmetic; does not rerun numerical arrays.')


def policies(directory, reference, whole):
    directory = Path(directory); proofpath = directory / 'thread_policies.json'; proof = read(proofpath)
    need(proof['status'] == 'passed_same_basis_thread_policy_comparison', 'Policy verifier not passed')
    out = []
    for row in proof['rows']:
        basename = row['path'].replace('\\', '/').rstrip('/').split('/')[-1]
        r = trial(directory / basename, whole)
        compatible(reference, r, PHYSICS_KEYS + HOST_KEYS)
        need(r['identity']['mode'] == 'shared', 'Policy trial is not shared')
        need(r['affinity'] == reference['affinity'], 'Thread-policy affinity changed')
        need(row['full_array_scaled_error'] <= 1e-10 and row['numerical_cancellation_stress_error'] <= 1e-10, 'Policy array gate')
        need([row[k] for k in ('native', 'blas', 'action')] == [r['identity'][k] for k in POLICY_KEYS], 'Policy key mismatch')
        mapping = {'compute_total': CORE, 'compute_plus_explicit_GC': INCLUSIVE}
        for k, value in row['warm'].items():
            close(value, r['metrics']['warm'][mapping.get(k, k)]['wall_seconds'], 'policy '+k)
        out.append(r)
    lookup = {(x['identity']['native_threads'], x['identity']['blas_threads'], x['identity']['action_threads']): x for x in out}
    need(len(lookup) == len(out), 'Duplicate policy')
    scans = {}
    for name, keys in {'native_at_BLAS32': [(v,32,64) for v in (4,8,16,32,64)], 'BLAS_at_native8': [(8,v,64) for v in (1,16,32,64)]}.items():
        need(all(k in lookup for k in keys), 'Incomplete one-variable policy scan ' + name)
        scans[name] = [dict(native=k[0], blas=k[1], action=k[2], warm=lookup[k]['metrics']['warm'], HWM_GiB=lookup[k]['maximum_recorded_process_HWM_GiB']) for k in keys]
    return dict(proof_sha256=sha(proofpath), trials=out, one_variable_scans=scans,
                limitation='One fresh process per alternative policy; descriptive warm ranking, no replicated speedup certification.')


def summarize(results):
    verifier = Path(__file__).resolve().parents[1] / 'benchmark/compare_share.py'
    need(sha(verifier) == VERIFIER, 'Frozen numerical verifier source changed')
    nodes = {}
    for label, whole in (('epyc',256), ('xeon',96)):
        cases = {str(n): case(results / label / f'N{n}', whole) for n in (8,10)}
        nodes[label] = dict(pool_physical_cores=64, whole_node_physical_cores=whole, cases=cases,
                            policies=policies(results / label / 'N10', cases['10']['trials']['B1'], whole))
    cross = []
    for n in ('8','10'):
        ea, xa = nodes['epyc']['cases'][n], nodes['xeon']['cases'][n]
        compatible(ea['trials']['A1'], xa['trials']['A1'], PHYSICS_KEYS + POLICY_KEYS)
        for mode in ('baseline','shared'):
            for tag in ('cold','warm'):
                for metric in (CORE, INCLUSIVE):
                    e = ea['comparisons'][tag][metric][mode+'_median_seconds']
                    x = xa['comparisons'][tag][metric][mode+'_median_seconds']
                    cross.append(dict(N=int(n),mode=mode,pass_kind=tag,metric=metric,epyc_median_seconds=e,xeon_median_seconds=x,
                                      xeon_wall_over_epyc_wall=x/e,scope='Same policy and input, 64 physical cores balanced 32+32; cross-node hardware/runtime comparison, NOT SG-sharing speedup.'))
    return dict(schema='kk-small-benchmark-summary-v1',status='summarized_completed_N8_N10_receipts',script_sha256=sha(__file__),numerical_verifier_sha256=VERIFIER,nodes=nodes,cross_hardware_same_policy=cross,
                limits=['No N12 speedup extrapolation. N6 local concurrent runs are functional validation only.',
                        'Two samples per ABBA arm: medians and both pair differences are descriptive, not confidence intervals.',
                        'Matched core includes incidental GC already inside each core timer; inclusive adds explicit cleanup/between-pass GC once. Neither is whole process elapsed time.',
                        'CPU denominators: observed 64 physical-core pool and whole node256 EPYC /96 Xeon, not logical SMT counts. CPU sums use only matching timers.',
                        'HWM is max recorded process cumulative VmHWM at phase boundaries, not Slurm cgroup/aggregate job memory; null means unavailable.',
                        'Allocations are cumulative per timed scope, not memory peak. Proof statuses are consumed, raw full-array numerical replay remains the frozen verifier responsibility.',
                        'Gamma0 is a separate single four-anchor validation per process, not the full production16-channel OPE workload; absent phases are unavailable, never zero performance.',
                        'The earlier N12 1.518x calculation applies only to hypothetically removing the reverse operators stage. It is not a general candidate speedup upper bound: shared construction also avoids repeated terms generation, which was outside N12 operator timers.'])


def report(data):
    lines=['N8/N10 matched-core KK benchmark summary; no N12 speedup claim.']
    for node, val in data['nodes'].items():
        for n,c in val['cases'].items():
            for tag in ('cold','warm'):
                for metric in (CORE,INCLUSIVE):
                    x=c['comparisons'][tag][metric]
                    ratios=', '.join(f'{p["speedup"]:.4f}' for p in x['pairs'])
                    lines.append(f'{node} N{n} {tag} {metric}: A median {x["baseline_median_seconds"]:.6f}s; B median {x["shared_median_seconds"]:.6f}s; A/B median ratio {x["ratio_of_median_walls"]:.4f}; pair ratios [{ratios}]; both faster={x["both_pairs_faster"]}.')
                for mode, arms in (('baseline',('A1','A2')),('shared',('B1','B2'))):
                    core=c['comparisons'][tag][CORE][mode+'_median_seconds']
                    sg=c['comparisons'][tag]['BuildSegOperators'][mode+'_median_seconds']
                    comp=c['comparisons'][tag]['BuildCompOperator'][mode+'_median_seconds']
                    metrics=[c['trials'][k]['metrics'][tag][INCLUSIVE] for k in arms]
                    busy=sum(m['cpu_seconds'] for m in metrics)/sum(m['wall_seconds'] for m in metrics)
                    hwm=[c['trials'][k]['maximum_recorded_process_HWM_GiB'] for k in arms]
                    peak=max(h for h in hwm if h is not None) if any(h is not None for h in hwm) else None
                    lines.append(f'  {mode}: SG {sg:.6f}s ({100*sg/core:.2f}% core), composite {comp:.6f}s ({100*comp/core:.2f}% core); pooled inclusive CPU {busy:.3f} cores = {100*busy/64:.2f}% of64 / {100*busy/val["whole_node_physical_cores"]:.2f}% whole node; max recorded process HWM {peak}GiB.')
        for scan, rows in val['policies']['one_variable_scans'].items():
            lines.append(f'{node} N10 single-variable scan {scan} (one process per alternative; descriptive only):')
            for r in rows:
                w=r['warm']; lines.append(f'  native={r["native"]}, BLAS={r["blas"]}, action={r["action"]}: warm core {w[CORE]["wall_seconds"]:.6f}s; plus explicit GC {w[INCLUSIVE]["wall_seconds"]:.6f}s; SG {w["BuildSegOperators"]["wall_seconds"]:.6f}s; composite {w["BuildCompOperator"]["wall_seconds"]:.6f}s; HWM {r["HWM_GiB"]}GiB.')
    lines.append('Same-policy hardware ratios (Xeon wall / EPYC wall), kept separate from reuse gains:')
    lines += [f'N{x["N"]} {x["mode"]} {x["pass_kind"]} {x["metric"]}: {x["xeon_wall_over_epyc_wall"]:.4f}' for x in data['cross_hardware_same_policy']]
    lines.append('Gamma0 independent diagnostic: one four-anchor validation per process, NOT full production16-channel OPE; excluded from KK totals/rankings.')
    lines.append('node N trial | terms s | SG s | composite s | actions s | projection s | diagnostic total s')
    for node,val in data['nodes'].items():
        for n,c in val['cases'].items():
            for arm in ('A1','B1','B2','A2'):
                g=c['trials'][arm]['Gamma0_diagnostic']
                if g['status']=='not_measured':
                    lines.append(f'{node} N{n} {arm} | unavailable: {g["OPE_status"]}')
                else:
                    values=' | '.join(f'{g["categories"][k]["wall_seconds"]:.6f}' for k in GAMMA_PHASES)
                    lines.append(f'{node} N{n} {arm} | {values} | {g["total"]["wall_seconds"]:.6f}')
    lines += data['limits']
    lines.append('Full SG/composite shares, CPU/GC/allocation counters, HWM and one-variable policy scans are in the JSON.')
    return '\n'.join(lines)+'\n'


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path,help='Directory containing epyc/ and xeon/')
    ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args(); data=summarize(a.results)
    a.output.mkdir(parents=True,exist_ok=True)
    (a.output/'benchmark_summary.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    (a.output/'benchmark_summary.txt').write_text(report(data),encoding='utf-8')
    print(json.dumps({'status':data['status'],'output':str(a.output.resolve()),'script_sha256':data['script_sha256']}))


if __name__=='__main__':
    main()
