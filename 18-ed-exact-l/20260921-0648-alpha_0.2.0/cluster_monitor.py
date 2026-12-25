#!/usr/bin/env python3
"""Read-only 020 monitor, adapted from cpu_refactor_20260914/cluster_monitor.py."""
import argparse
import csv
import json
import re
import subprocess
import time
from collections import deque
from datetime import datetime, timezone
from pathlib import Path

DEFAULT_ROOT = Path('/nfs/work/researcher/alpha_0.1.0_memory/alpha_0.2.0_split_18868a7_20260921')


def read_json(path):
    return json.loads(path.read_text()) if path.exists() else {}


def tail(path):
    if not path.exists():
        return ''
    with path.open('rb') as stream:
        stream.seek(max(0, path.stat().st_size - 16384))
        return stream.read().decode('utf-8', errors='replace')


def discover(root):
    """Use submission records, never match jobs by a hardcoded name cache."""
    jobs = []
    deployment = read_json(root / 'deployment.json')
    for n, jid in deployment.get('jobs', {}).items():
        output = root / 'results' / ('n' + n)
        jobs.append(dict(id=str(jid).split(';')[0], name='n' + n + '/pipeline',
                         output=output, telemetry=output / 'telemetry',
                         log=root / 'results' / ('n%s-%s.out' % (n, str(jid).split(';')[0])),
                         cores=deployment['profiles'][n]['cpus'], stage='pipeline'))
    manifests = [root / 'submission.json'] if (root / 'submission.json').exists() else sorted(root.glob('results/**/submission.json'))
    for manifest in manifests:
        record = read_json(manifest)
        output = manifest.parent
        for stage, jid in record['jobs'].items():
            jobs.append(dict(id=str(jid), name='n%s/%s' % (record['N'], stage),
                             output=output, telemetry=output / 'telemetry' / stage,
                             log=output / ('slurm-%s-%s.out' % (stage, jid)),
                             cores=record.get('job_profiles', {}).get(stage, {}).get('cpus', record['cpus_per_sector']), stage=stage))
    return jobs


def queue_snapshot():
    result = subprocess.run(['squeue', '-h', '-o', '%i|%T|%M|%N|%R'],
                            capture_output=True, text=True, check=True)
    return {p[0]: dict(state=p[1], elapsed=p[2], node=p[3], reason=p[4])
            for line in result.stdout.splitlines() if len(p := line.split('|', 4)) == 5}


def samples(path):
    """Stream samples; retain only a short CPU window and the RSS high-water mark."""
    recent = deque(maxlen=11)
    peak = 0
    first = None
    if path.exists():
        with path.open(newline='') as stream:
            for row in csv.DictReader(stream):
                # A writer may still be completing the last CSV line.
                try:
                    point = (float(row['elapsed_seconds']), float(row['live_own_cpu_seconds']),
                             int(row['aggregate_rss_bytes']), row['timestamp_utc'])
                except (ValueError, TypeError):
                    continue
                first = first or point
                peak = max(peak, point[2])
                recent.append(point)
    if not recent:
        return dict(peak_bytes=None, current_bytes=None, realtime_cores=None,
                    average_cores=None, sample_age_seconds=None)
    last, start = recent[-1], recent[0]
    def rate(a, b):
        return (b[1] - a[1]) / (b[0] - a[0]) if b[0] > a[0] and b[1] >= a[1] else None
    age = (datetime.now(timezone.utc) - datetime.fromisoformat(last[3])).total_seconds()
    return dict(peak_bytes=peak, current_bytes=last[2], realtime_cores=rate(start, last),
                average_cores=rate(first, last), sample_age_seconds=max(0, age))


def inspect(job, queue):
    live = queue.get(job['id'])
    report = read_json(job['telemetry'] / 'resources.json')
    metrics = samples(job['telemetry'] / 'samples.csv')
    log = tail(job['log'])
    lines = [line for line in log.splitlines() if 'stage =' in line]
    latest = lines[-1] if lines else ''
    stage = re.search(r'stage = "([^"]+)"', latest)
    progress = stage.group(1) if stage else '-'
    if progress == 'anchor_wait':
        anchor = re.search(r'anchors/([^/\"]+)\.jls', latest)
        progress += ':' + (anchor.group(1) if anchor else '?')
    elif latest:
        event = re.search(r'event = "([^"]+)"', latest)
        if event:
            progress += ':' + event.group(1)
    state = live['state'] if live else 'UNKNOWN'
    if not live and report:
        state = 'PROCESS_DONE' if report.get('exitcode') == 0 else 'FAILED'
    marker = (job['output'] / ('ANALYSIS_COMPLETE' if job['stage'] == 'analysis' else 'COMPLETE')
              if job['stage'] in ('analysis', 'pipeline') else job['telemetry'] / 'COMPLETE')
    evidence = 'marker present' if marker.exists() else ('exit=0; no stage marker' if report.get('exitcode') == 0 else 'not complete')
    if report.get('exitcode') not in (None, 0):
        evidence = 'exit=' + str(report['exitcode'])
    if report:
        metrics['peak_bytes'] = report.get('peak_sampled_aggregate_rss_bytes')
        cpu, wall = report.get('child_cpu_seconds'), report.get('wall_seconds')
        metrics['average_cores'] = cpu / wall if cpu is not None and wall else None
    # Ended processes and old pipeline samples are not current task telemetry.
    stale = metrics['sample_age_seconds'] is not None and metrics['sample_age_seconds'] > 15
    if report or not live or live['state'] != 'RUNNING' or stale:
        metrics['current_bytes'] = metrics['realtime_cores'] = None
    job_text = tail(job['telemetry'] / 'job.txt')
    node = re.search(r'(?<!\w)NodeList=(\S+)', job_text)
    allocation = re.search(r'AllocTRES=(\S+)', job_text)
    result = dict(id=job['id'], name=job['name'], state=state,
                  elapsed=live['elapsed'] if live else ('%.1fm' % (report['wall_seconds'] / 60) if report.get('wall_seconds') is not None else '-'),
                  node=live['node'] if live else (node.group(1) if node else '-'),
                  reason=live['reason'] if live and live['state'] == 'PENDING' else '',
                  requested_physical_cores=job['cores'],
                  allocated_tres=allocation.group(1) if allocation else None,
                  progress=progress, evidence=evidence, stale_samples=stale,
                  wall_seconds=report.get('wall_seconds'), log=str(job['log']), **metrics)
    result['average_core_utilization_percent'] = (100 * metrics['average_cores'] / job['cores']
                                                if metrics['average_cores'] is not None else None)
    result['error_tail'] = '\n'.join(log.splitlines()[-5:]) if ('ERROR:' in log or 'slurmstepd: error:' in log) else ''
    return result


def display(rows):
    print(datetime.now().astimezone().isoformat(timespec='seconds'))
    print('Job   Task                     State         Node                 Job time   CPU now/avg(c)  Avg/use   RSS now/peak GB')
    def number(value):
        return '-' if value is None else '%.2f' % value
    for row in rows:
        cpu = '%s/%s' % (number(row['realtime_cores']), number(row['average_cores']))
        rss = '/'.join(number(row[k] / 1e9 if row[k] is not None else None) for k in ('current_bytes', 'peak_bytes'))
        print(f"{row['id']:<5} {row['name']:<24} {row['state']:<13} {row['node']:<20} {row['elapsed']:<10} {cpu:<15} {number(row['average_core_utilization_percent']):>6}% {rss:>17}")
        print('      %s | %s%s%s' % (row['progress'], row['evidence'],
              ' | ' + row['reason'] if row['reason'] else '',
              ' | samples stale' if row['stale_samples'] and row['state'] == 'RUNNING' else ''))
        if row['allocated_tres']:
            print('      physical cores requested=%s; Slurm allocation: %s' % (row['requested_physical_cores'], row['allocated_tres']))
        if row['error_tail']:
            print(row['error_tail'])
    print('CPU c = equivalent busy cores; avg/use divides by requested physical cores. GB = 1e9 bytes.')
    print('Live CPU uses ~10s sample differences; final average uses child CPU/wall. Missing/stale current values = -.')
    print('PROCESS_DONE/marker = process or pipeline evidence, not an independent physics acceptance verdict.')
    print('Running Job time includes probes/waits; ended rows show measured process minutes. Slurm cpu may count SMT threads; mem is allocation, not RSS.')
    print('No cross-node speedup or independent physics acceptance inferred; --json includes exact process wall_seconds and log paths.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT, help='deployment root or one DAG output directory')
    parser.add_argument('--watch', type=float, metavar='SECONDS', help='refresh in foreground until Ctrl-C')
    parser.add_argument('--json', action='store_true', help='machine-readable snapshot')
    args = parser.parse_args()
    if args.watch is not None and args.watch <= 0:
        parser.error('--watch must be positive')
    while True:
        jobs = discover(args.root)
        if not jobs:
            parser.error('no deployment.json jobs or submission.json found under ' + str(args.root))
        queue = queue_snapshot()
        rows = [inspect(job, queue) for job in jobs]
        if args.json:
            print(json.dumps(rows, ensure_ascii=False), flush=True)
        else:
            display(rows)
        if args.watch is None:
            break
        time.sleep(args.watch)


if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        pass
