"""Reproducible accounting of completed Job3243; no solver or benchmark execution."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import tomllib

GIB = 2**30


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def category(label):
    if label in ('basis_load', 'full_L0_load', 'full_L1_load'):
        return label
    for prefix in ('kk_L0_L1', 'kk_L1_L0', 'gamma2_L0_L0'):
        if label == prefix + '_operators':
            return label
        if label.startswith(prefix + '_action_'):
            return prefix + '_actions'
    if label in ('rank2_candidate_operators', 'rank2_phi_action'):
        return label
    raise ValueError('Unknown phase category: ' + label)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workspace', type=Path, default=Path(__file__).resolve().parents[3])
    ap.add_argument('--output', type=Path, default=Path(__file__).resolve().parent)
    a = ap.parse_args()
    base = a.workspace / 'zhou_v0.0.5/n12_extended_20261010'
    receipt = base / 'receipts/completion_3243_3244'
    paths = {
        'resources': receipt / 'resources_3243.json',
        'phases': receipt / 'extended_ope/phases.toml',
        'scientific_summary': receipt / 'extended_ope/summary.toml',
        'producer': base / 'ope/extended_ope.jl',
        'batch_workflow': base / 'deploy/run_ope.sh',
        'monitor': base / 'deploy/resource_monitor.py',
        'old_ab_review': a.workspace / 'zhou_v0.0.4/cpu_ab_20261005/REVIEW.md',
        'old_ab_completed': a.workspace / 'zhou_v0.0.4/cpu_ab_20261005/results_review_20261006/summary.json',
        'samples': Path(__file__).resolve().parent / 'inputs/samples_3243.tsv',
        'hardware': Path(__file__).resolve().parent / 'inputs/hardware_snapshot.txt',
        'slurm_samples': Path(__file__).resolve().parent / 'inputs/slurm_snapshots_3243.tsv',
        'original_segment_builder': a.workspace / 'n12_kk_ope_20261002/vendor/FuzzifiED.jl/src/so3lver/core/seg_operator.jl',
    }
    r = json.loads(paths['resources'].read_text(encoding='utf-8'))
    rows = tomllib.loads(paths['phases'].read_text(encoding='utf-8'))['phases']
    science = tomllib.loads(paths['scientific_summary'].read_text(encoding='utf-8'))
    assert sha(paths['producer']) == science['script_sha'], 'Receipt/producer source mismatch'
    assert sha(paths['original_segment_builder']) == 'a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6'
    assert r['exit_code'] == 0 and not r['rss_guard_triggered']
    assert len({x['label'] for x in rows}) == len(rows), 'Duplicate stages invalidate disjoint sum'
    groups = {}
    keys = ('wall_seconds', 'cpu_seconds', 'allocated_bytes', 'gc_seconds')
    for row in rows:
        assert row['status'] == 'passed'
        assert all(math.isfinite(row[k]) and row[k] >= 0 for k in keys)
        assert math.isclose(row['busy_cores'], row['cpu_seconds'] / row['wall_seconds'], rel_tol=1e-10)
        cat = category(row['label'])
        out = groups.setdefault(cat, {'category': cat, 'stage_count': 0, **dict.fromkeys(keys, 0)})
        out['stage_count'] += 1
        for key in keys:
            out[key] += row[key]
    whole_wall = r['child_wall_seconds']
    totals = {k: sum(x[k] for x in rows) for k in keys}
    for group in groups.values():
        group.update(
            percent_whole_workflow_wall=100 * group['wall_seconds'] / whole_wall,
            average_busy_cores=group['cpu_seconds'] / group['wall_seconds'],
            cumulative_allocated_GiB=group['allocated_bytes'] / GIB,
            gc_percent_stage_wall=100 * group['gc_seconds'] / group['wall_seconds'],
        )
    assert totals['wall_seconds'] <= whole_wall
    total_kk_build = sum(groups[k]['wall_seconds'] for k in ('kk_L0_L1_operators', 'kk_L1_L0_operators'))
    total_kk_action = sum(groups[k]['wall_seconds'] for k in ('kk_L0_L1_actions', 'kk_L1_L0_actions'))
    with paths['samples'].open(encoding='utf-8', newline='') as f:
        samples = list(csv.DictReader(f, delimiter='\t'))
    durations = {'below_1_core': 0., '1_to_8_cores': 0., '8_to_32_cores': 0., '32_or_more_cores': 0.}
    peak_interval_cores = 0.
    for prev, nxt in zip(samples, samples[1:]):
        dt = float(nxt['elapsed_seconds']) - float(prev['elapsed_seconds'])
        dc = float(nxt['sampled_cumulative_cpu_seconds_lower_bound']) - float(prev['sampled_cumulative_cpu_seconds_lower_bound'])
        assert dt > 0 and dc >= -1e-8
        busy = dc / dt
        peak_interval_cores = max(peak_interval_cores, busy)
        key = 'below_1_core' if busy < 1 else '1_to_8_cores' if busy < 8 else '8_to_32_cores' if busy < 32 else '32_or_more_cores'
        durations[key] += dt
    peak_sample = max(samples, key=lambda x: int(x['rss_bytes']))
    assert int(peak_sample['rss_bytes']) == r['peak_sampled_aggregate_rss_bytes']
    sampled_cpu = float(samples[-1]['sampled_cumulative_cpu_seconds_lower_bound'])
    assert math.isclose(sampled_cpu, r['proc_last_sample']['sampled_cumulative_cpu_seconds_lower_bound'])
    memory = {
        'sampled_aggregate_RSS_GiB': r['peak_sampled_aggregate_rss_bytes'] / GIB,
        'wait4_individual_process_MaxRSS_GiB': r['wait4_maxrss_kib'] * 1024 / GIB,
        'Slurm_reported_MaxRSS_GiB': r['slurm_maximum_task_rss_bytes'] / GIB,
        'EPYC_Slurm_RealMemory_GiB': 376000 / 1024,
        'proposed_job_cap_GiB': 350,
        'cap_minus_observed_Slurm_MaxRSS_GiB': 350 - r['slurm_maximum_task_rss_bytes'] / GIB,
        'cap_divided_by_observed_Slurm_MaxRSS': 350 * GIB / r['slurm_maximum_task_rss_bytes'],
        'node_RealMemory_minus_cap_GiB': 376000 / 1024 - 350,
        'capacity_assessment': 'Same serial N12 saved-window workflow plausibly fits 350 GiB based on completed Xeon receipt; EPYC/candidate measurement required, not a guarantee for larger windows, simultaneous workers or larger N.',
        'accounting_caveat': 'Different process/cgroup/sampling scopes; do not identify the Slurm-minus-proc discrepancy as cache, leakage or duplicated pages without additional instrumentation.',
    }
    old = json.loads(paths['old_ab_completed'].read_text(encoding='utf-8'))
    output = {
        'schema': 'job3243-accounting-v1', 'job_id': r['job_id'],
        'scientific_identity': {k: science[k] for k in ('N', 'g', 'source_run_sha', 'basis_sha', 'L0_payload_sha', 'L1_payload_sha', 'package_sha', 'script_sha')},
        'inputs': {k: {'path': str(p.resolve()), 'sha256': sha(p)} for k, p in paths.items()},
        'analyzer_sha256': sha(Path(__file__)),
        'whole_workflow': {k: r[k] for k in ('child_wall_seconds', 'final_cpu_seconds', 'physical_cores', 'average_busy_cores', 'average_percent_of_allocated_physical_cores', 'cpu_scope', 'slurm_scope', 'aggregate_rss_scope', 'wait4_maxrss_scope')},
        'N12_timed_phase_count': len(rows), 'categories': list(groups.values()),
        'N12_timed_totals': {**totals, 'cumulative_allocated_GiB': totals['allocated_bytes'] / GIB, 'percent_workflow_wall': totals['wall_seconds'] / whole_wall * 100, 'gc_percent_workflow_wall': totals['gc_seconds'] / whole_wall * 100},
        'unassigned_broader_workflow': {'wall_seconds': whole_wall - totals['wall_seconds'], 'percent_workflow_wall': 100 * (whole_wall - totals['wall_seconds']) / whole_wall, 'cpu_seconds_difference': r['final_cpu_seconds'] - totals['cpu_seconds'], 'scope': 'Includes N6 smoke, two Python verifiers, startup and N12 uninstrumented spaces/terms generation, L2 load, projections, Gram dots, reverse rank2 actions, explicit GC.gc() calls, exports, hashing and other work. Not an I/O measurement. No absolute phase timestamps to align sample intervals exactly.'},
        'bottlenecks': {'KK_operator_build_wall_seconds': total_kk_build, 'KK_operator_build_percent_workflow': 100 * total_kk_build / whole_wall, 'KK_actions_wall_seconds': total_kk_action, 'KK_actions_percent_workflow': 100 * total_kk_action / whole_wall, 'hypothetical_ratio_if_only_entire_reverse_operators_stage_removed': whole_wall / (whole_wall - groups['kk_L1_L0_operators']['wall_seconds']), 'hypothesis_scope': 'Upper bound only for savings restricted to this one measured stage, NOT a general candidate speedup bound. Reverse composite assembly remains required; shared candidate also avoids duplicate terms generation outside original N12 operator timers. Original unassigned wall cannot be decomposed from these receipts.'},
        'sampling': {'rows': len(samples), 'covered_seconds': sum(durations.values()), 'CPU_seconds_lower_bound': sampled_cpu, 'difference_from_wait4_CPU_seconds': r['final_cpu_seconds'] - sampled_cpu, 'interval_busy_core_duration_seconds': durations, 'maximum_interval_busy_cores': peak_interval_cores, 'peak_RSS_timestamp': peak_sample['timestamp'], 'errors': sum(int(x['stat_read_errors']) for x in samples), 'scope': 'CPU increments of per-PID maxima are a sampled lower bound, including delayed observations; interval bins are approximate and not phase assignments.'},
        'memory': memory,
        'production_policy': {'Julia_pool': 96, 'allocated_physical_cores': 96, 'one_SMT_per_core': True, 'build_native': 8, 'build_BLAS': 64, 'action_workers': 64, 'BLAS_during_action': 1, 'projection_BLAS': 64},
        'historical_AB_evidence': {'N10_allocation_candidate_eigensolver_aggregate': old['experiments']['alloc']['10']['eigensolver_aggregate'], 'N10_tiling_warm_prepare': old['experiments']['tiled']['10']['phase_speedups']['warm_prepare_all'], 'N12_native_probe_summed_median_seconds': old['previous_N12_native_probe_summed_median_seconds'], 'scope': 'These are distinct older kernels/workflows. Typed composite allocation candidate is already deployed; its old speedup is not an incremental forecast for this optimization.'},
    }
    a.output.mkdir(parents=True, exist_ok=True)
    (a.output / 'accounting_3243.json').write_text(json.dumps(output, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    with (a.output / 'phase_categories_3243.csv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(next(iter(groups.values()))))
        writer.writeheader(); writer.writerows(groups.values())
    lines = [
        'Job3243 measured performance accounting; source provenance in accounting_3243.json',
        f'Whole shell workflow: {whole_wall:.3f} s, {r["average_busy_cores"]:.3f} busy cores / 96 = {r["average_percent_of_allocated_physical_cores"]:.3f}%.',
        'Category | wall s | whole-wall % | average cores | cumulative allocated GiB | GC s',
    ]
    lines += [f'{x["category"]} | {x["wall_seconds"]:.3f} | {x["percent_whole_workflow_wall"]:.3f} | {x["average_busy_cores"]:.3f} | {x["cumulative_allocated_GiB"]:.3f} | {x["gc_seconds"]:.3f}' for x in groups.values()]
    lines += [
        f'Timed N12 sum: {totals["wall_seconds"]:.3f} s; unassigned broader workflow: {whole_wall-totals["wall_seconds"]:.3f} s.',
        output['unassigned_broader_workflow']['scope'],
        f'Timed allocations: {totals["allocated_bytes"]/GIB:.3f} GiB cumulative churn, NOT peak memory; excludes uninstrumented allocation. TIMED-STAGE GC {totals["gc_seconds"]:.3f} s ({100*totals["gc_seconds"]/whole_wall:.3f}% of workflow); included in stage wall, NOT whole-process GC total. Explicit GC.gc() outside timers remains in unassigned wall.',
        'Per-phase hwm_kib is cumulative process high-water, not stage-local live memory.',
        f'RSS GiB: proc sampled aggregate {memory["sampled_aggregate_RSS_GiB"]:.3f}; wait4 individual max {memory["wait4_individual_process_MaxRSS_GiB"]:.3f}; Slurm reported {memory["Slurm_reported_MaxRSS_GiB"]:.3f}.',
        memory['accounting_caveat'],
        f'350 GiB cap / observed Slurm peak = {memory["cap_divided_by_observed_Slurm_MaxRSS"]:.3f}; observed headroom {memory["cap_minus_observed_Slurm_MaxRSS_GiB"]:.3f} GiB.',
        memory['capacity_assessment'],
        'Read recommendations.txt for source evidence, NUMA policy and bounded next tests. No benchmark or job submission performed by this analysis.',
    ]
    (a.output / 'accounting_3243.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
