import json
from pathlib import Path

root = Path('/nfs/work/researcher/dqcp_production_20261212.oCWNFh/timing')
for point in sorted(root.glob('timing_*')):
    chain = point / 'chain-0'
    latest = chain / 'checkpoints/latest'
    record = {'point': point.name}
    if latest.exists():
        checkpoint = json.loads((latest.parent / latest.read_text().strip() / 'manifest.json').read_text())
        record.update(sweep=checkpoint['sweep'], measurements=checkpoint['measurements'])
    for f in (chain / 'logs').glob('*.json'):
        run = json.loads(f.read_text())
        record.update(job=run.get('slurm', {}).get('JOB_ID'), status=run.get('status'), wall_s=run.get('wall_s'), max_rss_kib=run.get('max_rss_kib'), solver=run.get('solver'), exit=run.get('exit_code'))
    print(json.dumps(record))
