"""Validate only file integrity and input binding. No physical decisions or recalculation."""
import hashlib,json,sys
from pathlib import Path
jobs=Path(sys.argv[1])
raw=(jobs/'a1cmp/run/comparison.json').read_bytes()
data=json.loads(raw)
assert (json.dumps(data, indent=2, allow_nan=False)+"\n").encode()==raw
assert list(data)[-1]=="primary_failed_budgets"
for key,source in (('estimate_sha256','a1mc/run/estimate.json'),('reference_sha256','a1ed/run/ref/reference.json')):
    assert data[key]==hashlib.sha256((jobs/source).read_bytes()).hexdigest()
assert len(data['rows'])==2
for row in data['rows']:
    assert {'beta','G','K','E0','E1','gap','failed_finite_tests'}<=row.keys()
    for k in ('G','K'):
        assert set(row[k]['entries'])=={'DD','DP','PP'}
