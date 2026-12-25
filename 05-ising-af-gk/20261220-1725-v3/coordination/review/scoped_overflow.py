"""Finite JSON contradiction. Run from MC worktree under python -B."""
import types,sys,subprocess,math
pin='c7d76cb18f5878dfcd6d307660649dd71f029b36'
for n in 'model spectrum transport evidence audit'.split():
    mod=sys.modules[n]=types.ModuleType(n)
    exec(compile(subprocess.check_output(['git','show',pin+':experiments/ising_af_gk/'+n+'.py']),n+'.py','exec'),vars(mod))
import audit,transport
r=dict(spectra={'L0-':[-1e308]},matrices={'projected':{'L0-':[1e308]}},
       predictions=[{} for _ in range(4)],mc_coverage=dict(grids=[dict(source='unavailable') for _ in range(4)]))
transport.encode(r)
audit.describe(r)
delta=next(x for x in r['rows'] if x['label']=='L0-')['deterministic']['projected']
assert math.isinf(delta)
try:transport.encode(r)
except ValueError:print('GAP finite contradictory inputs produce a nonserializable report')
else:raise AssertionError
