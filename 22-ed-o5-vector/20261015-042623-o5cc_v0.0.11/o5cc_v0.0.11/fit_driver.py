"""o5cc_v0.0.11: the o5_v0.0.7 independent-N fit driver, unchanged, with the o5cc channel worker.

The frozen o5_v0.0.7/fit_driver.py is loaded as a module and only three names are rebound:
  HERE      -> this directory (worker.jl, dimensions.json copy, source snapshot of *.py/*.jl here)
  validate  -> same checks, plus the two o5cc solver methods
  core.source_snapshot -> o5_v0.0.6 snapshot + the o5cc files the worker includes
Search, objective, resume logic, resource control and receipts are the o5_v0.0.7 code.
usage: identical to o5_v0.0.7/fit_driver.py
"""
import importlib.util
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
O57 = REPO / 'o5_v0.0.7'
sys.path.insert(0, str(O57))
spec = importlib.util.spec_from_file_location('o5_v007_fit_driver', O57 / 'fit_driver.py')
fd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fd)
core = fd.core

EXTRA = [REPO / 'o5cc_v0.0.1' / f for f in ('common_cc.jl', 'symmetry.jl', 'xhalf.jl', 'streaming.jl', 'zeroweight.jl')]
EXTRA += [REPO / 'o5cc_v0.0.10' / 'root_c2.jl', O57 / 'objective.py', O57 / 'score_bound.py', O57 / 'fit_driver.py']
METHODS = ('dense_exact_irrep', 'dual_block_certified', 'dense_exact_irrep_sector', 'dual_g3_certified')

if (HERE / 'dimensions.json').read_bytes() != (O57 / 'dimensions.json').read_bytes():
    raise SystemExit('dimensions.json differs from o5_v0.0.7')

_snapshot = core.source_snapshot
def source_snapshot(code_root, project):
    result = _snapshot(code_root, project)
    result.update({str(p.resolve()): core.sha_file(p) for p in EXTRA})
    return result

def _validate_frozen(report, cfg, expected_sources):
    import tomllib
    data = tomllib.loads(report.read_text(encoding='utf-8'))
    side = Path(str(report) + '.sha256')
    if not side.exists() or side.read_text(encoding='utf-8').strip() != core.sha_file(report):
        raise ValueError('worker receipt SHA mismatch')
    if data.get('status') != 'complete' or data.get('config') != cfg:
        raise ValueError('worker not complete or config mismatch')
    provenance = data.get('source_sha256', {})
    if not provenance:
        raise ValueError('worker source identity missing')
    if str((HERE / 'worker.jl').resolve()) not in provenance:
        raise ValueError('worker source identity incomplete')
    for path, digest in provenance.items():
        if expected_sources.get(path) != digest:
            raise ValueError('worker source identity differs')
    rows = data.get('points', [])
    if len(rows) != len(cfg['points']):
        raise ValueError('missing candidate point')
    for row, point in zip(rows, cfg['points']):
        if any(row[k] != point[k] for k in ('id', 'U1', 'h1')) or row.get('status') != 'accepted':
            raise ValueError('candidate identity/status mismatch')
        es = row['energies']
        if len(es) != cfg['count'] or not all(math.isfinite(x) for x in es):
            raise ValueError('invalid selected energies')
        for field, limit in (('max_H_residual', 1e-8), ('max_C2_residual', 1e-6), ('orthogonality', 1e-8), ('independent_energy_error', 1e-8)):
            x = row[field]
            if not math.isfinite(x) or not 0 <= x < limit:
                raise ValueError(f'failed certificate {field}')
        if not math.isfinite(row['span_min_singular_value']) or not 1 - 1e-7 <= row['span_min_singular_value'] <= 1 + 1e-8:
            raise ValueError('independent target subspace mismatch')
        if row['method'] not in METHODS:
            raise ValueError('unvalidated solver')
    return data

fd.HERE = HERE
fd.validate = _validate_frozen
core.source_snapshot = source_snapshot

if __name__ == '__main__':
    fd.main()
