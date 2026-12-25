"""Replay the saved measurement, with the production propagator and all anchors."""
import hashlib, json, sys
from pathlib import Path
import numpy as np
from dqcp_v2 import stabilization as st
from dqcp_v2.current_campaign import make_propagator, measure_spin_current

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    path = Path(sys.argv[1])
    if digest(path) != '39f6e85702f2b2f90777368bdcdc1e15f749cf16f4bcf52875c134636a3b8cc5':
        raise ValueError('Unexpected failure record')
    with np.load(path, allow_pickle=False) as z:
        c = json.loads(str(z['config']))
        p = c['plan']
        prop = make_propagator(c['propagator_kind'], p['N'], p['g'], p['dt'])
        layers = prop.layer(z['fields'])[:, None]
        report = dict(chain=int(z['chain_id']), sweep=int(z['sweep']), original_error=str(z['error']),
                      failure_sha256=digest(path), stabilization_sha256=digest(st.__file__))
    validate = st._validate_dd_cuts
    def traced(d, logs, occ, tol, cid):
        scale = np.maximum(1., np.linalg.norm(d, axis=(-2,-1)))
        rough = np.linalg.norm(d @ d - d, axis=(-2,-1)) / scale
        res, spread = validate(d, logs, occ, tol, cid)
        report.update(tolerance=tol, loaded_cuts=len(d), float64_residual=float(max(rough)),
                      checked_residual=res, logdet_spread=spread, max_norm=float(max(scale)),
                      trace_residual=float(max(abs(np.trace(d,axis1=-2,axis2=-1)-occ)/scale)))
        return res, spread
    st._validate_dd_cuts = traced
    data = measure_spin_current(layers, tuple(map(tuple,p['pairs'])))
    v = data['current_J'][0]
    if len(v) != len(p['pairs']) or not np.isfinite(v).all() or 'checked_residual' not in report:
        raise ArithmeticError('Missing DD validation or invalid measurement')
    report.update(pairs=len(v), status='REPLAY_PASS')
    print(json.dumps(report, allow_nan=False, indent=2), flush=True)

if __name__ == '__main__':
    main()
